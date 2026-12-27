"""Classification of spatial theta curves with the Yamada polynomial.

A theta curve is a graph with two vertices of degree 3 joined by three arcs (chains of
degree-2 nodes, possibly a single edge). Three backends are available:

* ``topoly``: ``topoly.yamada`` with topoly's own Yamada implementation (``chiral=True`` gives the handedness).
* ``knotpy``: ``topoly.yamada(backend='knotpy')``: topoly's diagram, polynomial computed by knotpy.
* ``fast``: ``topoly.yamada(backend='fast')``: topoly's diagram, integer-coefficient polynomial code.
* ``yamada``: the UIUC-ESDL Yamada library builds the diagram and computes the polynomial, which is
  looked up in ``yamada_types.py`` (see ``theta_yamada.py``); independent of topoly and knotpy.

The three topoly backends share topoly's diagram and name lookup; the UIUC library is fully independent.

All return the same dict: ``method``, ``name`` (e.g. ``T3_1``, ``None`` if not in the tables),
``chirality`` (``'+'``, ``'-'`` or ``None`` when achiral/unknown) and ``polynomial`` (not for topoly).
Chirality ``+`` is the curve as listed in the knotpy table and ``-`` its mirror image.
"""
import logging
import hashlib
import json
import os
import re
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from itertools import combinations, islice

import networkx as nx

log = logging.getLogger(__name__)

METHODS = ('topoly', 'knotpy', 'fast', 'yamada')
# Graph attribute holding each method's result ('theta_classification' predates the other methods).
CLASSIFICATION_ATTRS = {'topoly': 'theta_classification', 'knotpy': 'knotpy_classification',
                        'fast': 'fast_classification', 'yamada': 'yamada_classification'}
METHOD_LABELS = {'topoly': 'topoly', 'knotpy': 'topoly/knotpy', 'fast': 'topoly/fast', 'yamada': 'Yamada (UIUC)'}
# Graph attributes stored with each theta result (caches and reports).
THETA_RESULT_ATTRS = ('theta_classification', 'theta_classification_error', 'knotted_yamada',
                      'knotpy_classification', 'fast_classification', 'yamada_classification')
MAX_THETA_CURVES = 10000
# 3: topoly 1.3.1 fixed its Yamada implementation and added the knotpy/fast backends; older cached
# classifications and knotted theta searches are recomputed.
THETA_CACHE_VERSION = 3
KNOTTED_THETA_SEARCH_VERSION = 3
MAX_KNOTTED_THETAS = 10000
MAX_THETA_CANDIDATES = 20000
MAX_THETA_CYCLES = 20000
THETA_SEARCH_SECONDS = 14400
CHECKPOINT_SECONDS = 60
TIME_LIMIT_WARNING = "Theta search incomplete: time limit reached"


class KnottedThetaResults(list):
    """Search results with explicit limits and classification uncertainties."""
    def __init__(self, values=(), warnings=(), examined=0, total=None):
        super().__init__(values)
        self.warnings = list(warnings)
        self.examined = examined
        self.total = len(self) if total is None else total


def _knotted_results_cache_path(labels, edges_key, result_limit, candidate_limit, cycle_limit):
    return _theta_cache_path('knotted',
        [KNOTTED_THETA_SEARCH_VERSION, result_limit, candidate_limit, cycle_limit, labels, edges_key])


def _search_hash_from_path(path):
    """Extract the hex hash from a theta_knotted_*.json path."""
    import re
    m = re.search(r'theta_knotted_([0-9a-f]{64})(?:\.json)?$', path)
    return m.group(1) if m else None


def _build_theta_graph(entry, nodes, graph, validate=True):
    """Reconstruct one NetworkX theta graph from a serialised dict entry.
    validate=False skips is_theta_graph / has_edge checks (safe for trusted DB rows).
    Raises ValueError on invalid data."""
    node_ids = entry['nodes']
    edge_ids = entry['edges']
    if (not isinstance(node_ids, list) or not isinstance(edge_ids, list)
            or any(type(i) is not int or not 0 <= i < len(nodes) for i in node_ids)
            or len(set(node_ids)) != len(node_ids)
            or any(not isinstance(e, list) or len(e) != 2
                   or any(type(i) is not int or not 0 <= i < len(nodes) or i not in node_ids
                          for i in e)
                   for e in edge_ids)):
        raise ValueError("invalid node or edge indices")
    selected = [nodes[i] for i in node_ids]
    theta = nx.Graph()
    theta.add_nodes_from((n, dict(graph.nodes[n])) for n in selected)
    theta.add_edges_from((nodes[u], nodes[v]) for u, v in edge_ids)
    if validate and (not is_theta_graph(theta) or any(not graph.has_edge(u, v) for u, v in theta.edges())):
        raise ValueError("invalid theta in results cache")
    for attr in THETA_RESULT_ATTRS:
        if attr in entry:
            theta.graph[attr] = entry[attr]
    kc = entry.get('knotted_constituent')
    if kc:
        theta.graph['knotted_constituent'] = {
            'nodes': [nodes[i] for i in kc['node_indices']], 'knot': kc['knot']}
    return theta


def _serialize_theta(theta, idx):
    d = {'nodes': [idx[n] for n in theta],
         'edges': [[idx[u], idx[v]] for u, v in theta.edges()]}
    for attr in THETA_RESULT_ATTRS:
        val = theta.graph.get(attr)
        if val is not None:
            d[attr] = val
    kc = theta.graph.get('knotted_constituent')
    if kc:
        d['knotted_constituent'] = {'node_indices': [idx[n] for n in kc['nodes']],
                                    'knot': kc['knot']}
    return d


def _progress_db():
    import graph_algorithms as ga
    db = ga._theta_db()
    db.execute("""CREATE TABLE IF NOT EXISTS theta_search_progress (
        search_hash TEXT PRIMARY KEY,
        state_json  TEXT NOT NULL
    )""")
    return db


def _save_search_progress(search_hash, state):
    """Checkpoint an unfinished knotted theta search so a restarted search can resume it."""
    db = _progress_db()
    db.execute("INSERT OR REPLACE INTO theta_search_progress (search_hash, state_json) VALUES (?, ?)",
               (search_hash, json.dumps(state, separators=(',', ':'), allow_nan=False)))
    db.commit()


def _load_search_progress(search_hash):
    try:
        row = _progress_db().execute(
            "SELECT state_json FROM theta_search_progress WHERE search_hash=?", (search_hash,)).fetchone()
        return json.loads(row[0]) if row else None
    except Exception as e:
        log.warning("Could not read knotted theta search checkpoint %s: %s", search_hash[:16], e)
        return None


def _delete_search_progress(search_hash):
    db = _progress_db()
    db.execute("DELETE FROM theta_search_progress WHERE search_hash=?", (search_hash,))
    db.commit()


def _save_knotted_results(path, found, idx, warnings, examined):
    import json as _j
    import graph_algorithms as ga
    _ser = lambda theta: _serialize_theta(theta, idx)
    search_hash = _search_hash_from_path(path)
    if search_hash:
        db = ga._theta_db()
        db.execute("DELETE FROM theta_results WHERE search_hash=?", (search_hash,))
        db.execute("DELETE FROM theta_search_meta WHERE search_hash=?", (search_hash,))
        db.executemany(
            "INSERT INTO theta_results (search_hash, entry_idx, entry_json) VALUES (?, ?, ?)",
            [(search_hash, i, _j.dumps(_ser(t), separators=(',', ':'), allow_nan=False))
             for i, t in enumerate(found)],
        )
        db.execute("INSERT INTO theta_search_meta (search_hash, warnings_json, examined) VALUES (?, ?, ?)",
                   (search_hash, _j.dumps(warnings), examined))
        db.commit()
        if os.path.exists(path):
            os.remove(path)
    else:
        ga._write_json(path, {'results': [_ser(t) for t in found],
                               'warnings': warnings, 'examined': examined})


def _load_knotted_results(path, graph, nodes, limit=None):
    import json as _j
    import graph_algorithms as ga
    search_hash = _search_hash_from_path(path)
    if search_hash:
        db = ga._theta_db()
        meta = db.execute(
            "SELECT warnings_json, examined FROM theta_search_meta WHERE search_hash=?",
            (search_hash,),
        ).fetchone()
        if meta is not None:
            total = db.execute(
                "SELECT COUNT(*) FROM theta_results WHERE search_hash=?", (search_hash,)
            ).fetchone()[0]
            sql = "SELECT entry_json FROM theta_results WHERE search_hash=? ORDER BY entry_idx"
            if limit is not None:
                sql += f" LIMIT {int(limit)}"
            rows = db.execute(sql, (search_hash,)).fetchall()
            try:
                found = [_build_theta_graph(_j.loads(r[0]), nodes, graph, validate=False) for r in rows]
                return KnottedThetaResults(found, _j.loads(meta[0]), meta[1], total=total)
            except (KeyError, TypeError, IndexError, ValueError) as e:
                log.warning("Invalid theta DB entry for %s; recomputing: %s", search_hash[:16], e)
                return None
    # Fallback: JSON file (lazy migration into SQLite).
    data = ga._read_json(path)
    if data is None:
        return None
    try:
        all_results = data['results']
        total = len(all_results)
        found_all = [_build_theta_graph(e, nodes, graph) for e in all_results]
        # Migrate to SQLite so future loads are cheap.
        if search_hash:
            try:
                _save_knotted_results(path, found_all,
                                      {n: i for i, n in enumerate(nodes)},
                                      data.get('warnings', []), data.get('examined', 0))
            except Exception as mig_e:
                log.warning("theta results migration failed for %s: %s", search_hash[:16], mig_e)
        found = found_all[:limit] if limit is not None else found_all
        return KnottedThetaResults(found, data.get('warnings', []), data.get('examined', 0), total=total)
    except (KeyError, TypeError, IndexError, ValueError) as e:
        log.warning("Invalid knotted theta results cache %s; recomputing: %s", path, e)
        return None


def _knotted_search_setup(graph, result_limit=MAX_KNOTTED_THETAS, candidate_limit=MAX_THETA_CANDIDATES,
                          cycle_limit=MAX_THETA_CYCLES):
    """Return (ordered graph, ordered nodes, node index, results cache path) for a knotted theta search,
    or None when node IDs do not have distinct string representations."""
    ordered = nx.Graph()
    ordered.add_nodes_from((n, dict(graph.nodes[n])) for n in sorted(graph, key=str))
    ordered.add_edges_from(sorted((tuple(sorted((u, v), key=str)) for u, v in graph.edges()),
                                  key=lambda edge: tuple(map(str, edge))))
    if len({str(n) for n in ordered}) != len(ordered):
        return None
    nodes_ord = list(ordered)
    labels = [(type(n).__module__, type(n).__qualname__, repr(n)) for n in nodes_ord]
    idx = {n: i for i, n in enumerate(nodes_ord)}
    edges_key = [[idx[u], idx[v]] for u, v in ordered.edges()]
    path = _knotted_results_cache_path(labels, edges_key, result_limit, candidate_limit, cycle_limit)
    return ordered, nodes_ord, idx, path


def discard_time_limited_search(graph):
    """Delete the cached default knotted theta search of `graph` if it stopped at the time limit, so the next
    search starts again from the beginning with the current THETA_SEARCH_SECONDS. (The cache key does not
    include the time limit, so the old, incomplete result would otherwise be reused.) A checkpoint of an
    interrupted, unfinished search is kept: resuming it already uses the current time limit.
    Returns (candidates examined, results) of the deleted search, or None if nothing was deleted."""
    import graph_algorithms as ga
    setup = _knotted_search_setup(graph)
    if setup is None:
        return None
    _ordered, nodes, _idx, path = setup
    results = _load_knotted_results(path, graph, nodes, limit=0)  # also migrates a legacy JSON file
    if results is None or not any(w.startswith(TIME_LIMIT_WARNING) for w in results.warnings):
        return None
    search_hash = _search_hash_from_path(path)
    db = ga._theta_db()
    db.execute("DELETE FROM theta_results WHERE search_hash=?", (search_hash,))
    db.execute("DELETE FROM theta_search_meta WHERE search_hash=?", (search_hash,))
    db.commit()
    if os.path.exists(path):
        os.remove(path)
    return results.examined, results.total


def knotted_thetas_search_key(graph):
    """Identifier of the default knotted theta search of `graph` (same for every load of a structure)."""
    setup = _knotted_search_setup(graph)
    return _search_hash_from_path(setup[3]) if setup else None


def load_knotted_thetas_from_cache(graph, limit=1000):
    """Return cached knotted theta search results for `graph`, or None if not cached.

    limit caps the number of NetworkX graphs built (same as find_knotted_thetas display_limit).
    Pass limit=None to load all (expensive for large caches).
    """
    setup = _knotted_search_setup(graph)
    if setup is None:
        return None
    _ordered, nodes_ord, _idx, path = setup
    result = _load_knotted_results(path, graph, nodes_ord, limit=limit)
    if result is not None and result.total > len(result):
        result.warnings.append(
            f'Showing first {len(result)} of {result.total} cached results '
            f'(memory limit; navigate through the shown results).')
    return result


def find_knotted_thetas(graph, positions=None, params=None, *, result_limit=MAX_KNOTTED_THETAS,
                        candidate_limit=MAX_THETA_CANDIDATES, cycle_limit=MAX_THETA_CYCLES,
                        time_limit=THETA_SEARCH_SECONDS, dual=False, display_limit=1000, progress=None):
    """Search cycle-plus-path theta subdivisions, prioritizing cached knotted cycles.

    A nontrivial Yamada label or a knotted constituent cycle is evidence of knotting.
    Trivial or unlisted Yamada labels cannot prove a theta curve is unknotted.
    Limits are checked between operations; a single classification can exceed the deadline.

    display_limit caps how many results are reconstructed as NetworkX graphs when loading
    from cache (ignored during dual/precompute, which always loads all). The full count is
    available as result.total even when the list is shorter.

    An unfinished search is checkpointed every CHECKPOINT_SECONDS; a later call with the same graph
    and limits resumes it (keeping its elapsed time). `progress`, if a dict, is updated with
    'examined', 'found', 'cycles' and 'resumed' while the search runs.
    """
    import graph_algorithms as ga
    if min(result_limit, candidate_limit, cycle_limit, time_limit) <= 0:
        raise ValueError("Theta search limits must be positive")
    deadline = time.monotonic() + time_limit
    _setup = _knotted_search_setup(graph, result_limit, candidate_limit, cycle_limit)
    if _setup is None:
        raise ValueError("Theta search requires distinct string representations of node IDs")
    ordered, _nodes_ord, _idx, _results_path = _setup
    by_str = {str(n): n for n in ordered}
    _load_limit = None if dual else display_limit
    _cached = _load_knotted_results(_results_path, graph, _nodes_ord, limit=_load_limit)
    if _cached is not None:
        if _cached.total > len(_cached):
            _cached.warnings.append(
                f'Showing first {len(_cached)} of {_cached.total} cached results '
                f'(memory limit; navigate through the shown results).')
        if dual:
            _updated = False
            for _theta in _cached:
                for _m in METHODS:
                    if CLASSIFICATION_ATTRS[_m] not in _theta.graph and _add_classification(_theta, positions, _m):
                        _updated = True
            if _updated:
                try:
                    _save_knotted_results(_results_path, _cached, _idx,
                                          list(_cached.warnings), _cached.examined)
                except Exception as _e:
                    log.warning("Failed to update knotted theta results cache: %s", _e)
        return _cached
    cached = ga._cache_read(ga._knot_cache_path(graph, positions, 500, params=params))
    seeds, cached_cycles = [], {}
    invalid_cache = 0
    if isinstance(cached, dict) and isinstance(cached.get('loops_analyzed'), list):
        for entry in cached['loops_analyzed']:
            try:
                nodes = [by_str[n] for n in entry['nodes']]
                if (len(nodes) < 3 or len(set(nodes)) != len(nodes)
                        or not all(ordered.has_edge(u, v) for u, v in zip(nodes, nodes[1:] + nodes[:1]))):
                    raise ValueError("invalid cycle")
                edges = frozenset(frozenset((u, v)) for u, v in zip(nodes, nodes[1:] + nodes[:1]))
                cached_cycles[edges] = entry['homfly']
            except (KeyError, TypeError, ValueError):
                invalid_cache += 1
                log.warning("Invalid cached cycle ignored during theta search")
        loops = cached.get('loops', [])
        if not isinstance(loops, list):
            invalid_cache += 1
            log.warning("Invalid cached knotted loop list ignored during theta search")
            loops = []
        for loop in loops:
            try:
                nodes = [by_str[n] for n in loop['nodes']]
                if (len(nodes) >= 3 and len(set(nodes)) == len(nodes)
                        and all(ordered.has_edge(u, v) for u, v in zip(nodes, nodes[1:] + nodes[:1]))
                        and ga.classify_homfly({loop['knot']: loop['prob'],
                                               '0_1': loop['unknot_prob']}) is not None):
                    seeds.append((nodes, loop['knot']))
                else:
                    raise ValueError("invalid knotted loop")
            except (KeyError, TypeError, ValueError):
                invalid_cache += 1
                log.warning("Invalid cached knotted loop ignored during theta search")

    seen_cycles, seen_thetas, found, cycle_labels = set(), set(), [], {}
    examined, cycles_examined, unknown, unproven, uncertain_cycles = 0, 0, 0, 0, 0
    reason = None
    _pending = {}  # key -> Future[homfly_result] for pre-submitted HOMFLY computations
    _pool = ThreadPoolExecutor(max_workers=max(1, (os.cpu_count() or 2) - 2))

    def cycle_key(cycle):
        return frozenset(frozenset((u, v)) for u, v in zip(cycle, cycle[1:] + cycle[:1]))

    def edges_digest(edges):
        """Compact, graph-load independent ID of an edge set (seen sets are checkpointed)."""
        pairs = sorted(tuple(sorted(_idx[n] for n in e)) for e in edges)
        return hashlib.sha1(json.dumps(pairs, separators=(',', ':')).encode()).hexdigest()[:24]

    # Resume an interrupted search (server crash or restart) from its last checkpoint.
    _search_hash = _search_hash_from_path(_results_path)
    _started = time.monotonic()
    _elapsed_before = 0.0
    _done_cycles = set()      # digests of cycles fully processed before the checkpoint
    _current_cycle = None     # digest of the cycle being processed (redone on resume)
    _last_checkpoint = time.monotonic()
    _checkpoint = _load_search_progress(_search_hash) if _search_hash else None
    if _checkpoint is not None:
        try:
            found = [_build_theta_graph(e, _nodes_ord, graph, validate=False) for e in _checkpoint['found']]
            seen_thetas = set(_checkpoint['seen_thetas'])
            _done_cycles = set(_checkpoint['done_cycles'])
            examined = int(_checkpoint['examined'])
            unknown = int(_checkpoint['unknown'])
            unproven = int(_checkpoint['unproven'])
            uncertain_cycles = int(_checkpoint['uncertain_cycles'])
            cycles_examined = len(_done_cycles)
            _elapsed_before = float(_checkpoint['elapsed'])
            deadline -= _elapsed_before
            log.info("Resuming knotted theta search %s: %d candidates examined, %d found, %.0fs elapsed",
                     _search_hash[:16], examined, len(found), _elapsed_before)
            if dual:
                for _theta in found:
                    for _m in METHODS:
                        _add_classification(_theta, positions, _m)
        except (KeyError, TypeError, IndexError, ValueError) as e:
            log.warning("Invalid knotted theta search checkpoint %s ignored: %s", _search_hash[:16], e)
            found, seen_thetas, _done_cycles = [], set(), set()
            examined = unknown = unproven = uncertain_cycles = cycles_examined = 0
            _elapsed_before = 0.0
            deadline = time.monotonic() + time_limit
            _checkpoint = None

    def report_progress():
        if progress is not None:
            progress.update(examined=examined, found=len(found), cycles=cycles_examined,
                            resumed=_checkpoint is not None)

    def checkpoint(force=False):
        nonlocal _last_checkpoint
        report_progress()
        now = time.monotonic()
        if not _search_hash or (not force and now - _last_checkpoint < CHECKPOINT_SECONDS):
            return
        _last_checkpoint = now
        try:
            _save_search_progress(_search_hash, {
                'found': [_serialize_theta(t, _idx) for t in found],
                'seen_thetas': sorted(seen_thetas),
                'done_cycles': sorted(_done_cycles - {_current_cycle}),
                'examined': examined, 'unknown': unknown, 'unproven': unproven,
                'uncertain_cycles': uncertain_cycles,
                'elapsed': _elapsed_before + now - _started})
        except Exception as e:
            log.warning("Could not checkpoint knotted theta search: %s", e)

    report_progress()

    def _cycle_coords(cycle):
        coords = []
        for n in cycle:
            coord = graph.nodes[n].get('coords')
            if coord is None and positions is not None:
                coord = positions.get(n)
            if coord is None:
                raise ValueError(f"No 3D coordinates for node {n!r}")
            coords.append([float(c) for c in coord])
        return coords

    def cycle_label(cycle):
        nonlocal uncertain_cycles
        key = cycle_key(cycle)
        if key in cycle_labels:
            return cycle_labels[key]
        result = cached_cycles.get(key)
        if result is None:
            if key in _pending:
                fut = _pending.pop(key)
            else:
                try:
                    fut = _pool.submit(ga._isolated_homfly, _cycle_coords(cycle), 500)
                except ValueError:
                    cycle_labels[key] = None
                    return None
            try:
                result = fut.result()
            except Exception:
                cycle_labels[key] = None
                return None
        try:
            cycle_labels[key] = ga._checked_homfly_label(result, 'a theta constituent cycle')
        except (RuntimeError, ValueError, TypeError):
            uncertain_cycles += 1
            cycle_labels[key] = None
        return cycle_labels[key]

    def _prefetch_theta_cycles(theta, exclude_key):
        """Submit HOMFLY for theta constituent cycles not already cached or pending."""
        for _c in nx.simple_cycles(theta):
            key = cycle_key(_c)
            if len(_c) >= 3 and key != exclude_key and key not in cycle_labels and key not in _pending:
                c = ga.canonical_cycle(_c, ordered.degree)
                result = cached_cycles.get(key)
                if result is None:
                    try:
                        _pending[key] = _pool.submit(ga._isolated_homfly, _cycle_coords(c), 500)
                    except ValueError:
                        pass

    def process_cycle(cycle, knot):
        nonlocal examined, unknown, unproven, uncertain_cycles, reason
        cycle_nodes = set(cycle)
        cycle_edges = cycle_key(cycle)
        branches = [n for n in cycle if ordered.degree(n) >= 3]
        cycle_knot = knot
        cycle_checked = knot is not None
        for u, v in combinations(branches, 2):
            if time.monotonic() >= deadline:
                reason = "time limit reached"
                return
            allowed = (set(ordered) - cycle_nodes) | {u, v}
            paths_graph = ordered.subgraph(allowed)
            for path in nx.all_simple_paths(paths_graph, u, v):
                if time.monotonic() >= deadline:
                    reason = "time limit reached"
                    return
                if len(path) == 2 and frozenset((u, v)) in cycle_edges:
                    continue
                edges = edges_digest(cycle_edges | frozenset(frozenset(e) for e in zip(path, path[1:])))
                if edges in seen_thetas:
                    continue
                checkpoint()
                seen_thetas.add(edges)
                theta = nx.Graph()
                theta.add_nodes_from((n, dict(ordered.nodes[n])) for n in cycle + path)
                theta.add_edges_from(zip(cycle, cycle[1:] + cycle[:1]))
                theta.add_edges_from(zip(path, path[1:]))
                if not is_theta_graph(theta):
                    raise ValueError("Theta search produced an invalid subdivision")
                examined += 1
                if not cycle_checked:
                    cycle_checked = True
                    label = cycle_label(cycle)
                    if label and label != '0_1':
                        cycle_knot = label
                knot = cycle_knot
                if time.monotonic() >= deadline:
                    if knot:
                        theta.graph['knotted_constituent'] = {'nodes': list(cycle), 'knot': knot}
                        theta.graph['theta_classification_error'] = 'Time limit reached before Yamada classification'
                        found.append(theta)
                    reason = "time limit reached"
                    return
                # Pre-submit constituent HOMFLY to run during Yamada/knotpy computation
                _prefetch_theta_cycles(theta, cycle_edges)
                # topoly first; the knotpy and fast backends and the UIUC library follow when topoly is
                # inconclusive, or always in dual mode (precompute), to validate the classifications.
                for _m in METHODS:
                    if _m == 'topoly' or dual or _resolved_name(theta) is None:
                        _add_classification(theta, positions, _m)
                name = _resolved_name(theta)
                witness = cycle
                if not knot and (not name or name == 'T0_1') and time.monotonic() < deadline:
                    for _constituent in nx.simple_cycles(theta):
                        if len(_constituent) < 3 or cycle_key(_constituent) == cycle_edges:
                            continue
                        constituent = ga.canonical_cycle(_constituent, ordered.degree)
                        label = cycle_label(constituent)
                        if label and label != '0_1':
                            knot, witness = label, constituent
                            break
                        if time.monotonic() >= deadline:
                            break
                if knot:
                    theta.graph['knotted_constituent'] = {'nodes': list(witness), 'knot': knot}
                if name and name != 'T0_1':
                    _src = next((c for c in map(theta.graph.get, (CLASSIFICATION_ATTRS[m] for m in METHODS))
                                 if c and c.get('name') and c['name'] != 'T0_1'), None)
                    if _src:
                        theta.graph['knotted_yamada'] = dict(_src)
                if name is None:
                    unknown += 1
                if knot or (name and name != 'T0_1'):
                    found.append(theta)
                    if len(found) >= result_limit:
                        reason = f"result limit ({result_limit}) reached"
                        return
                elif name == 'T0_1':
                    unproven += 1
                if time.monotonic() >= deadline:
                    reason = "time limit reached"
                    return
                if examined >= candidate_limit:
                    reason = f"candidate limit ({candidate_limit}) reached"
                    return

    for _c, knot in seeds:
        cycle = ga.canonical_cycle(_c, ordered.degree)
        key = edges_digest(cycle_key(cycle))
        if key in seen_cycles:
            continue
        seen_cycles.add(key)
        if key in _done_cycles:
            continue
        cycles_examined += 1
        _current_cycle = key
        _done_cycles.add(key)
        process_cycle(cycle, knot)
        if reason:
            break
        if cycles_examined >= cycle_limit:
            reason = f"cycle limit ({cycle_limit}) reached"
            break
    if not reason:
        for _c in nx.simple_cycles(ordered):
            if time.monotonic() >= deadline:
                reason = "time limit reached"
                break
            if len(_c) < 3:
                continue
            key = edges_digest(cycle_key(_c))
            if key in seen_cycles:
                continue
            seen_cycles.add(key)
            if key in _done_cycles:
                continue
            cycle = ga.canonical_cycle(_c, ordered.degree)
            cycles_examined += 1
            _current_cycle = key
            _done_cycles.add(key)
            process_cycle(cycle, None)
            if reason:
                break
            if cycles_examined >= cycle_limit:
                reason = f"cycle limit ({cycle_limit}) reached"
                break
    if not reason and time.monotonic() >= deadline:
        reason = "time limit reached"
    warnings = []
    if reason:
        warnings.append(f"Theta search incomplete: {reason}; {examined} candidates examined")
    if unknown:
        warnings.append(f"{unknown} theta candidate(s) have an unlisted or inconclusive Yamada classification")
    if uncertain_cycles:
        warnings.append(f"{uncertain_cycles} constituent cycle(s) had inconclusive HOMFLY results")
    if unproven:
        warnings.append(f"{unproven} theta candidate(s) have a trivial Yamada label, which does not prove they are unknotted")
    if invalid_cache:
        warnings.append(f"{invalid_cache} invalid cached loop record(s) were ignored")
    _pool.shutdown(wait=False, cancel_futures=True)
    _current_cycle = None
    report_progress()
    # Always cache the outcome, also when a limit was reached with nothing found: rerunning would hit
    # the same limit after hours of work. The warnings say the search was incomplete.
    try:
        _save_knotted_results(_results_path, found, _idx, warnings, examined)
        if _search_hash:
            _delete_search_progress(_search_hash)
    except Exception as e:
        log.warning("Failed to save knotted theta results cache: %s", e)
        checkpoint(force=True)
    return KnottedThetaResults(found, warnings, examined)


def _resolved_name(theta):
    """Theta curve name from the methods run so far: the first nontrivial name in METHODS order,
    else 'T0_1' if a method found the trivial curve, else None (no conclusive result)."""
    names = [(theta.graph.get(CLASSIFICATION_ATTRS[m]) or {}).get('name') for m in METHODS]
    return next((n for n in names if n and n != 'T0_1'), 'T0_1' if 'T0_1' in names else None)


def _add_classification(theta, positions, method):
    """Attach `method`'s result to `theta` (if not there yet); return True if one was added.

    A failure is recorded too, so reports show which methods could not classify the curve: as
    'theta_classification_error' for topoly (as before), else as a result with name None and 'error'."""
    attr = CLASSIFICATION_ATTRS[method]
    if attr in theta.graph or (method == 'topoly' and 'theta_classification_error' in theta.graph):
        return False
    try:
        theta.graph[attr] = cached_theta_classification(theta, positions, method=method)
    except Exception as e:
        log.warning("%s Yamada classification failed: %s", METHOD_LABELS[method], e)
        if method == 'topoly':
            theta.graph['theta_classification_error'] = str(e)
        else:
            theta.graph[attr] = {'method': method, 'name': None, 'chirality': None, 'polynomial': None,
                                 'error': str(e)}
    return True


def needs_reclassification(classification):
    """Whether a stored classification is missing, failed, or one the knotpy/fast backends produced from a PD code
    that was not a planar diagram (topoly before its vertex-orientation fix): a 0 polynomial, matched to a
    handcuff label such as h0_1, which no theta curve can have."""
    if not classification or classification.get('error'):
        return True
    raw = str(classification.get('raw') or '')
    return raw in ('0', 'Unknown') or raw.lstrip('+-').startswith('h')


def classify_arcs(item):
    """(arcs, method) -> classification, or the error result _add_classification records. For process pools."""
    arcs, method = item
    try:
        return _classify(arcs, method)
    except Exception as e:
        return {'method': method, 'name': None, 'chirality': None, 'polynomial': None, 'error': str(e)}


def purge_suspect_classifications(methods):
    """Delete the cached classifications of `methods` that needs_reclassification flags (also those of theta
    candidates outside any published result), so they are recomputed when needed. Returns the number deleted."""
    import graph_algorithms as ga
    db = ga._theta_db()
    stale = []
    for key, value in db.execute("SELECT key, value FROM theta_cache"):
        try:
            data = json.loads(value)
        except ValueError:
            continue
        if isinstance(data, dict) and data.get('method') in methods and needs_reclassification(data):
            stale.append((key,))
    db.executemany("DELETE FROM theta_cache WHERE key=?", stale)
    db.commit()
    return len(stale)


def reclassify_cached_thetas(graph, positions, methods, suspect_only=False, classify_many=None):
    """Recompute the `methods` classifications of the cached knotted theta search of `graph` (default limits) and
    store them in place: in the search's results and in the per-geometry classification cache. With suspect_only
    only results needs_reclassification flags are recomputed. classify_many maps a list of (arcs, method) to their
    classifications (default: one by one, e.g. pass a process pool's map). Returns None if the search is not
    cached, else counts: thetas, recomputed, changed."""
    import graph_algorithms as ga
    setup = _knotted_search_setup(graph)
    if setup is None:
        return None
    _ordered, nodes, idx, path = setup
    results = _load_knotted_results(path, graph, nodes, limit=None)
    if results is None:
        return None
    todo = []
    for theta in results:
        arcs = None
        for method in methods:
            attr = CLASSIFICATION_ATTRS[method]
            old = theta.graph.get(attr)
            if method == 'topoly' and 'theta_classification_error' in theta.graph:
                old = {'error': theta.graph['theta_classification_error']}
            if suspect_only and not needs_reclassification(old):
                continue
            arcs = arcs or _topoly_arcs(theta, positions)
            todo.append((theta, method, arcs, old))
    new = list((classify_many or (lambda items: map(classify_arcs, items)))([(a, m) for _, m, a, _ in todo]))
    changed = 0
    for (theta, method, arcs, old), result in zip(todo, new):
        attr = CLASSIFICATION_ATTRS[method]
        if method == 'topoly' and result.get('error'):
            theta.graph.pop(attr, None)
            theta.graph['theta_classification_error'] = result['error']
        else:
            theta.graph[attr] = result
            if method == 'topoly':
                theta.graph.pop('theta_classification_error', None)
            if not result.get('error'):
                ga._theta_db_write(_theta_cache_key('classification', [method, arcs]), result, replace=True)
        changed += (old or {}).get('raw') != result.get('raw') or bool(old and old.get('error')) != bool(result.get('error'))
    # the curve's label comes from the first method with a nontrivial result, as in the search
    for theta in results:
        source = next((c for c in map(theta.graph.get, (CLASSIFICATION_ATTRS[m] for m in METHODS))
                       if c and c.get('name') and c['name'] != 'T0_1'), None)
        if source:
            theta.graph['knotted_yamada'] = dict(source)
        else:
            theta.graph.pop('knotted_yamada', None)
    _save_knotted_results(path, list(results), idx, list(results.warnings), results.examined)
    return {'thetas': len(results), 'recomputed': len(todo), 'changed': changed}


def _add_yamada_classification(theta, positions):
    """Attach the UIUC-ESDL Yamada result to `theta`; return True if it was added."""
    return _add_classification(theta, positions, 'yamada')


def is_theta_graph(graph):
    """True if `graph` is a subdivision of the theta graph (two degree-3 nodes, three arcs)."""
    if graph.number_of_nodes() < 2 or not nx.is_connected(graph):
        return False
    degrees = [d for _, d in graph.degree()]
    if degrees.count(3) != 2 or any(d not in (2, 3) for d in degrees):
        return False
    return len(_theta_arcs(graph)) == 3


def find_theta_subgraphs(graph, limit=MAX_THETA_CURVES):
    """Find up to `limit` theta subdivisions, each represented by its three disjoint paths."""
    if limit < 1:
        raise ValueError("limit must be positive")
    ordered = nx.Graph()
    ordered.add_nodes_from((n, dict(graph.nodes[n])) for n in sorted(graph.nodes(), key=str))
    ordered.add_edges_from(sorted(
        (tuple(sorted((u, v), key=str)) for u, v in graph.edges()),
        key=lambda edge: (str(edge[0]), str(edge[1]))))
    component = {n: i for i, nodes in enumerate(nx.connected_components(ordered)) for n in nodes}
    branch_nodes = sorted((n for n in ordered if ordered.degree(n) >= 3), key=str)
    found, seen = [], set()
    for u, v in combinations(branch_nodes, 2):
        if component[u] != component[v]:
            continue
        try:
            paths = list(islice(nx.node_disjoint_paths(ordered, u, v), 3))
        except nx.NetworkXNoPath:
            continue
        if len(paths) < 3:
            continue
        theta = nx.Graph()
        theta.add_nodes_from((n, dict(ordered.nodes[n])) for path in paths for n in path)
        for path in paths:
            theta.add_edges_from(zip(path, path[1:]))
        if not is_theta_graph(theta):
            continue
        key = frozenset(frozenset(edge) for edge in theta.edges())
        if key in seen:
            continue
        seen.add(key)
        found.append(theta)
        if len(found) == limit:
            break
    return found


def _theta_cache_key(kind, payload):
    """SHA256 key used for SQLite-backed caches (classification)."""
    encoded = json.dumps([THETA_CACHE_VERSION, kind, payload], separators=(',', ':'), allow_nan=False)
    return hashlib.sha256(encoded.encode()).hexdigest()

def _theta_cache_path(kind, payload):
    """File path for JSON-backed caches (search, knotted — few files, larger payloads)."""
    import graph_algorithms as ga
    return os.path.join(ga.KNOT_CACHE_DIR, f'theta_{kind}_{_theta_cache_key(kind, payload)}.json')


def cached_theta_subgraphs(graph, limit=MAX_THETA_CURVES):
    """Cache completed theta searches, restoring node attributes from the current graph."""
    if limit < 1:
        raise ValueError("limit must be positive")
    nodes = list(graph)
    labels = [(type(n).__module__, type(n).__qualname__, repr(n)) for n in nodes]
    if len(set(labels)) != len(labels):
        log.warning("Theta search cache skipped: node representations are not unique")
        return find_theta_subgraphs(graph, limit)
    index = {n: i for i, n in enumerate(nodes)}
    edges = [[index[u], index[v]] for u, v in graph.edges()]
    path = _theta_cache_path('search', [limit, labels, edges])
    import graph_algorithms as ga
    data = ga._read_json(path)
    if data is not None:
        try:
            results = []
            for entry in data['results']:
                node_ids = entry['nodes']
                edge_ids = entry['edges']
                if (not isinstance(node_ids, list) or not isinstance(edge_ids, list)
                        or any(type(i) is not int or not 0 <= i < len(nodes) for i in node_ids)
                        or len(set(node_ids)) != len(node_ids)
                        or any(not isinstance(edge, list) or len(edge) != 2
                               or any(type(i) is not int or i not in node_ids for i in edge)
                               for edge in edge_ids)):
                    raise ValueError("invalid theta node or edge indices")
                selected = [nodes[i] for i in node_ids]
                theta = nx.Graph()
                theta.add_nodes_from((n, dict(graph.nodes[n])) for n in selected)
                theta.add_edges_from((nodes[u], nodes[v]) for u, v in edge_ids)
                if not is_theta_graph(theta) or any(not graph.has_edge(u, v) for u, v in theta.edges()):
                    raise ValueError("invalid theta subdivision")
                results.append(theta)
            if len(results) > limit:
                raise ValueError("too many theta subdivisions")
            return results
        except (KeyError, TypeError, IndexError, ValueError):
            log.warning("Invalid theta search cache %s; recomputing", path)
    results = find_theta_subgraphs(graph, limit)
    ga._write_json(path, {'results': [
        {'nodes': [index[n] for n in theta],
         'edges': [[index[u], index[v]] for u, v in theta.edges()]}
        for theta in results]})
    return results


def _theta_arcs(graph):
    """Node paths of the three arcs, each from one branch node to the other."""
    branch = [n for n in graph if graph.degree(n) == 3]
    if len(branch) != 2:
        return []
    u, w = branch
    arcs, seen = [], set()
    for first in graph.neighbors(u):
        if (u, first) in seen:
            continue
        path, prev, cur = [u, first], u, first
        while cur != w:
            nxts = [n for n in graph.neighbors(cur) if n != prev]
            if cur == u or len(nxts) != 1:
                return []
            prev, cur = cur, nxts[0]
            path.append(cur)
        seen.add((u, path[1]))
        seen.add((w, path[-2]))
        arcs.append(path)
    return arcs


def _topoly_arcs(graph, node_pos_3d=None):
    coords = {}
    for n in graph.nodes():
        c = graph.nodes[n].get('coords')
        if c is None and node_pos_3d and n in node_pos_3d:
            c = node_pos_3d[n]
        if c is None:
            raise ValueError(f"No 3D coordinates for node {n!r}")
        coords[n] = [float(c[0]), float(c[1]), float(c[2])]
    ids = {n: i for i, n in enumerate(graph.nodes())}
    return [[[ids[n]] + coords[n] for n in path] for path in _theta_arcs(graph)]


def _normalize_name(name):
    s = str(name).strip()
    # Prime theta curve, with optional .N variant suffix (e.g. T3_1, T4_1.1, +T5_2)
    m = re.match(r'^([+-]?)([tT]\d+[a-z]?_\d+(?:\.\d+)?)$', s)
    if m:
        return m.group(2).upper(), (m.group(1) or None)
    # Composite theta curve (connected sum or arc-sum, e.g. T0_1#+3_1, +T3_1#_3+T3_1)
    if re.match(r'^[+-]?[tT]\d', s):
        sign = s[0] if s[0] in '+-' else None
        return (s[1:] if sign else s).upper(), sign
    return None, None


# topoly.yamada selects its backend through a class attribute for the duration of a call, so calls with
# different backends must not overlap.
_TOPOLY_YAMADA_LOCK = threading.Lock()


def _classify_topoly(arcs, backend='topoly'):
    import topoly as tp
    with _TOPOLY_YAMADA_LOCK:
        res = tp.yamada(arcs, closure=tp.Closure.CLOSED, run_parallel=False, chiral=True, hide_trivial=False,
                        hide_rare=False, backend=backend)
    if isinstance(res, dict):
        res = max(res, key=res.get) if res else ''
    raw = str(res) if res else None
    name, chirality = _normalize_name(res)
    return {'method': backend, 'name': name, 'chirality': chirality, 'polynomial': None, 'raw': raw}


def _classify_yamada(arcs):
    import theta_yamada
    label, polynomial = theta_yamada.identify([[p[1:] for p in arc] for arc in arcs])
    name, chirality = _normalize_name(label)
    return {'method': 'yamada', 'name': name, 'chirality': chirality, 'polynomial': polynomial, 'raw': label}


def _classify(arcs, method):
    if method == 'yamada':
        return _classify_yamada(arcs)
    return _classify_topoly(arcs, backend=method)


def classify_theta_curve(subgraph, node_pos_3d=None, method='topoly'):
    """Classify a spatial theta curve by its Yamada polynomial.

    `subgraph` is a networkx graph whose nodes have a 'coords' attribute or appear in `node_pos_3d`.
    Raises ValueError if it is not a theta graph or coordinates are missing.
    """
    if method not in METHODS:
        raise ValueError(f"Unknown method {method!r}; expected one of {METHODS}")
    if not is_theta_graph(subgraph):
        raise ValueError("Not a theta graph: need two degree-3 nodes joined by three arcs")
    arcs = _topoly_arcs(subgraph, node_pos_3d)
    return _classify(arcs, method)


def cached_theta_classification(subgraph, node_pos_3d=None, method='topoly'):
    """Cache a successful classification separately for each method and geometry."""
    if method not in METHODS:
        raise ValueError(f"Unknown method {method!r}; expected one of {METHODS}")
    if not is_theta_graph(subgraph):
        raise ValueError("Not a theta graph: need two degree-3 nodes joined by three arcs")
    arcs = _topoly_arcs(subgraph, node_pos_3d)
    key = _theta_cache_key('classification', [method, arcs])
    import graph_algorithms as ga
    result = ga._theta_db_read(key)
    if (isinstance(result, dict) and result.get('method') == method
            and all(k in result for k in ('name', 'chirality', 'polynomial'))):
        return result
    if result is not None:
        log.warning("Invalid theta classification cache for key %s; recomputing", key[:16])
    result = _classify(arcs, method)
    ga._theta_db_write(key, result)
    return result
