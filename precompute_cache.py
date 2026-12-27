# -*- coding: utf-8 -*-
"""Precompute graph analyses and JSON/PDF reports for structures and chains.

For simplified and Topoly/Internal inputs available in data/ this computes, as the app does,
the whole-graph knotted loops, the obstruction families (k33, k5, k33knot, k5knot, k5contracted,
theta) and for each obstruction the knotted loops within it (original and simplified).  For
non-theta families the HOMFLY knot type of the full subgraph is also computed.  For knotted theta
curves the within-subgraph search classifies the three constituent cycles by HOMFLY — this is the
same analysis the app runs in the background after a theta search.
Results already in the cache are reused, so the script can be interrupted and restarted.

Knotted theta curves are classified with all four Yamada methods (topoly, topoly's knotpy and fast
backends, the UIUC Yamada library) to validate the classifications.

At the end of a run (or with --summary-report alone) a general report over all structures is written to
knot_cache/reports/_summary/summary.{pdf,json}: per structure and category the topology types found and
the number of subgraphs of each, followed by tables of the sums per category.

Usage: python precompute_cache.py [PDBID[CHAIN] ...] [--source simplified|topoly|both] [--methods k33 k5 k5contracted theta ...] [--no-subgraphs] [-j JOBS]
       python precompute_cache.py --summary-report [--source ...]
       python precompute_cache.py --refresh-reports [PDBID[CHAIN] ...] [--source ...]
       python precompute_cache.py --reclassify-theta knotpy fast [--suspect-only] [PDBID[CHAIN] ...] [--source ...]
       python precompute_cache.py --rerun-theta [PDBID[CHAIN] ...] --methods theta [--source ...]

--refresh-reports recomputes nothing: it publishes the knotted theta results found in theta_cache.db into
the reports (e.g. after copying theta_cache.db from the computer that ran the theta precomputation), then
rebuilds every report PDF and the summary report.

--reclassify-theta METHOD ... recomputes the given Yamada methods (topoly, knotpy, fast, yamada) for every
cached knotted theta curve without repeating the search, then republishes the reports, PDFs and summary.
Use it after installing a fixed topoly: knotpy and fast results of 0 / h0_1 cached with topoly 1.3.1 came
from non-planar diagrams.  With --suspect-only only failed, Unknown, 0 or h-prefixed results are
recomputed (much faster); suspect classification cache entries are dropped in both cases.

--rerun-theta deletes the cached knotted theta searches of the selected structures that stopped at the time
limit, then runs the precomputation, so they are searched again from the beginning with the current
THETA_SEARCH_SECONDS (e.g. after raising it). Otherwise such a search is reused as it is: its cache key does
not include the time limit. Searches that finished, or stopped at another limit, are kept; results of the
old search that the new one does not find stay in the report. Use --methods theta to run only that search.
"""
import argparse
import os
import re
import sys
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait

from graph_algorithms import (
    _cache_read, _checked_homfly_label, _knot_cache_path, cached_subgraph_homfly, expand_k5_embedding, find_k5_minors,
    find_knotted_k5_minors, find_knotted_loops, find_obstructions, simplify_subgraph_topoly, _log,
)
from graph_data import TopolyReduce, list_data_pdbids, load_graph_by_id, split_pdbid_chain
from graph_visualization import get_node_positions_3d
import theta_classification as tc
from theta_classification import find_knotted_thetas, load_knotted_thetas_from_cache
import structure_reports as reports
import summary_report

METHODS = ("k33", "k5", "k33knot", "k5knot", "k5contracted", "theta")
SIMPLIFY_METHOD = "kmt"
REPORT_CHECKPOINT_SIZE = 20


def simplified_ids():
    """Ids (PDBID + chain unless A) that have a simplified file, as listed by the app."""
    ids = []
    for pid in list_data_pdbids():
        p, chain = split_pdbid_chain(pid)
        if os.path.exists(f"data/{p}-{chain}_simplified.json"):
            ids.append(pid)
    return ids


def topoly_ids():
    """Selectable structure/chain IDs; missing coordinate files are fetched on load."""
    return list_data_pdbids()


_STATE = {}


def _validated_loops(graph, positions, params):
    loops = find_knotted_loops(graph, positions, tries=500, params=params)
    cache = _cache_read(_knot_cache_path(graph, positions, 500, params=params))
    if not isinstance(cache, dict) or not isinstance(cache.get('loops_analyzed'), list):
        raise RuntimeError('Completed loop analysis is unavailable in the cache')
    for entry in cache['loops_analyzed']:
        _checked_homfly_label(entry.get('homfly'), 'a precomputed cycle')
    return loops


def _context(pdbid, source="simplified"):
    """Per-process cached graph, node positions and cache params of a structure."""
    if source not in ("simplified", "topoly"):
        raise ValueError(f"Unsupported source: {source}")
    key = (pdbid, source)
    if key not in _STATE:
        pid, chain = split_pdbid_chain(pdbid)
        G, _ = load_graph_by_id(pdbid, source == "topoly", reduce=TopolyReduce.INTERNAL,
                                numbering="auth", merge_residues=False)
        params = dict(pdbid=pid, chain=chain, source=source, reduce=str(TopolyReduce.INTERNAL),
                      numbering="auth", merge_residues=False)
        _STATE[key] = (G, get_node_positions_3d(G), params)
    return _STATE[key]


def find_task(pdbid, method, source="simplified"):
    """Find the obstructions of one family."""
    if method not in METHODS:
        raise ValueError(f"Unsupported precomputation method: {method}")
    G, node_pos_3d, params = _context(pdbid, source)
    _log(f"{pdbid} {source}: {G.number_of_nodes()} nodes, {G.number_of_edges()} edges")
    if method in ("k33knot", "k5knot"):
        _validated_loops(G, node_pos_3d, params)
    kwargs = dict(node_pos_3d=node_pos_3d, params=dict(params)) if method in ("k33knot", "k5knot") else {}
    if method == "k5contracted":
        kwargs = dict(node_pos_3d=node_pos_3d)
    if method == "theta":
        subs = find_knotted_thetas(G, node_pos_3d, params, dual=True)
    elif method == "k5":
        subs = find_k5_minors(G, raise_on_timeout=True)
    elif method == "k5knot":
        subs = find_knotted_k5_minors(G, node_pos_3d, params, raise_on_timeout=True, time_limit=18000)
    else:
        subs = find_obstructions(G, method, **kwargs)
    _log(f"{pdbid} {method}: {len(subs)} subgraphs")
    return subs


def subgraph_task(pdbid, method, idx, sub, simplified, source="simplified"):
    G, node_pos_3d, params = _context(pdbid, source)
    selected = expand_k5_embedding(sub) if sub.graph.get('kind') == 'contracted K_5 minor' else G.edge_subgraph(sub.edges())
    shown = simplify_subgraph_topoly(selected, node_pos_3d, method=SIMPLIFY_METHOD) if simplified \
        else selected
    p = dict(params, subgraph_index=idx, simplified=simplified,
             simplify_method=SIMPLIFY_METHOD if simplified else None)
    loops = _validated_loops(shown, node_pos_3d, dict(p, within=method))
    result = {'status': 'complete', 'graph': reports.graph_data(shown),
              'knotted_loops': [reports.loop_data(loop, shown) for loop in loops],
              'contraction_disagreements': shown.graph.get('contraction_disagreements'),
              'contraction_disagreement_pairs': shown.graph.get('contraction_disagreement_pairs')}
    if method != 'theta':
        knot, probability = cached_subgraph_homfly(shown, node_pos_3d, tries=500,
                                                   params=dict(p, view="multi", obstruction_finder=method))
        if knot is None:
            raise RuntimeError('Subgraph HOMFLY failed or was inconclusive')
        result['homfly'] = {'knot': knot, 'probability': probability}
    return result


def whole_graph_task(pdbid, source="simplified"):
    G, positions, params = _context(pdbid, source)
    return [reports.loop_data(loop) for loop in _validated_loops(G, positions, params)]


def run(ids, methods, subgraphs, jobs, source="simplified", theta_subgraphs=False):
    failures = []
    warnings = []
    available = []
    for pdbid in ids:
        try:
            _context(pdbid, source)
        except Exception as e:
            failures.append(f'{pdbid} {source} loading: {e}')
            _log(f'{pdbid} {source}: loading failed: {e}')
        else:
            available.append(pdbid)
    with ProcessPoolExecutor(max_workers=jobs) as ex:
        pending = {ex.submit(whole_graph_task, pdbid, source): ('whole', pdbid, None) for pdbid in available}
        pending.update({ex.submit(find_task, pdbid, method, source): ('find', pdbid, method)
                        for pdbid in available for method in methods if method != 'theta'})
        sections = {}

        def publish(pdbid, method, section):
            graph, positions, params = _context(pdbid, source)
            reports.publish_section(graph, positions, params, method, section, generate_pdf=False)
            _log(f'{pdbid} {source}: report updated ({method})')

        while pending:
            finished, _ = wait(pending, return_when=FIRST_COMPLETED)
            for future in finished:
                kind, pdbid, info = pending.pop(future)
                if kind == 'whole':
                    try:
                        section = {'status': 'complete', 'results': future.result()}
                    except Exception as e:
                        failures.append(f'{pdbid} {source} knotted loops: {e}')
                        graph, positions, params = _context(pdbid, source)
                        reports.publish_failure(graph, positions, params, 'knotted_loops', e, generate_pdf=False)
                    else:
                        publish(pdbid, 'knotted_loops', section)
                    if 'theta' in methods:
                        pending[ex.submit(find_task, pdbid, 'theta', source)] = ('find', pdbid, 'theta')
                elif kind == 'find':
                    method = info
                    try:
                        found = future.result()
                    except Exception as e:
                        failures.append(f'{pdbid} {source} {method}: {e}')
                        graph, positions, params = _context(pdbid, source)
                        reports.publish_failure(graph, positions, params, method, e, generate_pdf=False)
                        continue
                    for warning in getattr(found, 'warnings', ()):
                        _log(f'{pdbid} {source} {method} warning: {warning}')
                        warnings.append(f'{pdbid} {source} {method}: {warning}')
                    for idx, sub in enumerate(found):
                        if 'theta_classification_error' in sub.graph:
                            failures.append(f"{pdbid} {source} theta #{idx + 1}: {sub.graph['theta_classification_error']}")
                    graph, positions, params = _context(pdbid, source)
                    reports.publish_found(graph, positions, params, method, found, generate_pdf=False)
                    _log(f'{pdbid} {source}: report updated ({method})')
                    run_subs = (subgraphs and method != 'theta') or (theta_subgraphs and method == 'theta')
                    sections[pdbid, method] = {'found': found, 'updates': [],
                                                'remaining': 2 * len(found) if run_subs else 0}
                    if run_subs:
                        for idx, sub in enumerate(found):
                            for simplified in (False, True):
                                task = ex.submit(subgraph_task, pdbid, method, idx, sub, simplified, source)
                                pending[task] = ('subgraph', pdbid, (method, idx, simplified))
                else:
                    method, idx, simplified = info
                    try:
                        detail = future.result()
                    except Exception as e:
                        failures.append(f'{pdbid} {source} {method} #{idx + 1} simplified={simplified}: {e}')
                        detail = {'status': 'failed', 'error': str(e)}
                    state = sections[pdbid, method]
                    state['updates'].append((state['found'][idx], 'simplified' if simplified else 'original',
                                             detail, None))
                    state['remaining'] -= 1
                    if len(state['updates']) >= REPORT_CHECKPOINT_SIZE or not state['remaining']:
                        graph, positions, params = _context(pdbid, source)
                        reports.update_found_batch(graph, positions, params, method, state['updates'],
                                                   generate_pdf=False)
                        state['updates'].clear()

        for pdbid in available:
            try:
                graph, positions, params = _context(pdbid, source)
                if reports.refresh_pdf(graph, positions, params):
                    _log(f'{pdbid} {source}: final PDF generated')
            except Exception as e:
                failures.append(f'{pdbid} {source} PDF generation: {e}')
    if warnings:
        _log('Warnings:\n' + '\n'.join(warnings))
    if failures:
        raise RuntimeError('Precomputation failed:\n' + '\n'.join(failures))


def import_cached_thetas(pdbid, source):
    """Publish the knotted theta results already in theta_cache.db (e.g. computed on another computer and copied
    here) into the structure's report, without searching. Returns the number of results, or None if not cached."""
    graph, positions, params = _context(pdbid, source)
    found = load_knotted_thetas_from_cache(graph, limit=None)
    if found is None:
        return None
    reports.publish_found(graph, positions, params, 'theta', found, generate_pdf=False)
    return len(found)


def _topoly_has_planarity_fix():
    try:
        import topoly.yamada_fast as yf
    except Exception:
        return False
    return hasattr(yf, '_repair_candidates')


def reclassify_thetas(selected, source, methods, suspect_only, ex):
    """Recompute cached theta classifications of `methods` per structure and republish the reports."""
    failures = []
    for pdbid in selected:
        try:
            graph, positions, params = _context(pdbid, source)
            stats = tc.reclassify_cached_thetas(
                graph, positions, methods, suspect_only=suspect_only,
                classify_many=lambda items: list(ex.map(tc.classify_arcs, items, chunksize=50)))
            if stats is None:
                _log(f"{pdbid} {source}: no cached knotted theta search")
                continue
            _log(f"{pdbid} {source}: {stats['recomputed']} classifications recomputed for "
                 f"{stats['thetas']} theta curves, {stats['changed']} changed")
            import_cached_thetas(pdbid, source)
            if reports.refresh_pdf(graph, positions, params):
                _log(f"{pdbid} {source}: report PDF refreshed")
        except Exception as e:
            failures.append(f"{pdbid} {source} theta reclassification: {e}")
    return failures


def rerun_theta(pdbid, source, failures):
    """Delete the structure's cached knotted theta search if it stopped at the time limit; return False if the
    structure cannot be loaded (the failure is recorded)."""
    try:
        graph, _positions, _params = _context(pdbid, source)
        deleted = tc.discard_time_limited_search(graph)
    except Exception as e:
        failures.append(f"{pdbid} {source} theta rerun: {e}")
        return False
    if deleted is None:
        _log(f"{pdbid} {source}: cached theta search did not stop at the time limit (or none); kept")
    else:
        _log(f"{pdbid} {source}: deleted theta search that stopped at the time limit ({deleted[0]} candidates "
             f"examined, {deleted[1]} results); searching again for up to {tc.THETA_SEARCH_SECONDS}s")
    return True


def write_summary_report(sources):
    """General report over every available structure of `sources`, from their report metadata."""
    entries = []
    for source in sources:
        for pdbid in (simplified_ids() if source == "simplified" else topoly_ids()):
            try:
                graph, positions, params = _context(pdbid, source)
                meta = reports.report_summary(graph, positions, params)
                entries.append((pdbid, source, meta, None if meta else 'no report yet'))
            except Exception as e:
                entries.append((pdbid, source, None, f'unavailable: {e}'))
    json_path, pdf_path = summary_report.write_summary(entries)
    _log(f"Summary report written: {pdf_path} (data: {json_path})")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("ids", nargs="*", help="structures, e.g. 4B56B (default: all available chains)")
    ap.add_argument("--source", choices=("simplified", "topoly", "both"), default="both",
                    help="input source to precompute (default: both; Topoly uses Internal reduction)")
    ap.add_argument("--methods", nargs="+", choices=METHODS, default=list(METHODS))
    ap.add_argument("--no-subgraphs", action="store_true",
                    help="only find the obstructions, skip the knot analysis within each of them")
    ap.add_argument("--theta-subgraphs", action="store_true",
                    help="also run original+simplified loop analysis within each knotted theta curve "
                         "(skipped by default; can produce many thousands of tasks)")
    ap.add_argument("--refresh-reports", action="store_true",
                    help="regenerate the report PDFs and the summary report without recomputing analyses; with "
                         "theta among --methods (the default) the knotted theta results found in theta_cache.db "
                         "(e.g. copied from another computer) are first published into the reports")
    ap.add_argument("--reclassify-theta", nargs="+", choices=tc.METHODS, metavar="METHOD",
                    help="recompute these Yamada methods (" + ", ".join(tc.METHODS) + ") for all cached knotted "
                         "theta curves, then refresh the reports and the summary")
    ap.add_argument("--suspect-only", action="store_true",
                    help="with --reclassify-theta: only recompute failed, Unknown, 0 or h-prefixed results")
    ap.add_argument("--rerun-theta", action="store_true",
                    help="search again, from the beginning, the selected structures whose cached knotted theta "
                         "search stopped at the time limit (e.g. after raising THETA_SEARCH_SECONDS)")
    ap.add_argument("--summary-report", action="store_true",
                    help="only write the general report over all structures (from existing reports) and exit")
    ap.add_argument("--migrate-theta-cache", action="store_true",
                    help="import existing theta_classification_*.json files into theta_cache.db and exit")
    ap.add_argument("-j", "--jobs", type=int, default=os.cpu_count() or 1,
                    help="number of parallel worker processes (default: all CPUs)")
    args = ap.parse_args()
    if args.migrate_theta_cache:
        from graph_algorithms import _theta_db_migrate
        n = _theta_db_migrate()
        _log(f"Migrated {n} theta classification entries into theta_cache.db")
        return
    if args.jobs < 1:
        ap.error("--jobs must be positive")
    if args.suspect_only and not args.reclassify_theta:
        ap.error("--suspect-only requires --reclassify-theta")
    if args.rerun_theta and (args.reclassify_theta or args.refresh_reports or args.summary_report):
        ap.error("--rerun-theta runs a search; it cannot be combined with --reclassify-theta, --refresh-reports "
                 "or --summary-report")
    if args.rerun_theta and 'theta' not in args.methods:
        ap.error("--rerun-theta requires theta among --methods")
    if args.reclassify_theta and args.refresh_reports:
        ap.error("--reclassify-theta already refreshes the reports")
    if set(args.reclassify_theta or ()) & {'knotpy', 'fast'} and not _topoly_has_planarity_fix():
        sys.exit("The installed topoly lacks the Yamada planarity fix: knotpy/fast would reproduce the wrong "
                 "results. Install topoly 1.3.2 or later first.")
    sources = ("simplified", "topoly") if args.source == "both" else (args.source,)
    if args.summary_report:
        write_summary_report(sources)
        return
    available = {source: (simplified_ids() if source == "simplified" else topoly_ids()) for source in sources}
    ids = [i.upper() if len(i) <= 4 else i[:4].upper() + i[4:] for i in args.ids]
    unknown = [i for i in ids if not any(
        i in available[source] or (source == 'topoly' and re.fullmatch(r'[0-9][A-Z0-9]{3}[A-Za-z0-9]*', i))
        for source in sources)]
    if unknown:
        sys.exit(f"No {args.source} input for: {', '.join(unknown)}")
    failures = []
    ex = None
    if args.reclassify_theta:
        n = tc.purge_suspect_classifications(args.reclassify_theta)
        _log(f"Dropped {n} suspect cached theta classifications")
        ex = ProcessPoolExecutor(max_workers=args.jobs)
    for source in sources:
        selected = ([pid for pid in ids if source == 'topoly' or pid in available[source]]
                    if ids else available[source])
        for pid in ids:
            if pid not in selected:
                _log(f"{pid} {source}: no input available; skipping")
        if ex is not None:
            failures += reclassify_thetas(selected, source, args.reclassify_theta, args.suspect_only, ex)
        elif args.refresh_reports:
            for pdbid in selected:
                try:
                    if 'theta' in args.methods:
                        count = import_cached_thetas(pdbid, source)
                        _log(f"{pdbid} {source}: " + ("no cached knotted theta search" if count is None else
                                                      f"{count} cached knotted theta curves published"))
                    graph, positions, params = _context(pdbid, source)
                    if reports.refresh_pdf(graph, positions, params):
                        _log(f"{pdbid} {source}: report PDF refreshed")
                    else:
                        _log(f"{pdbid} {source}: no existing report to refresh")
                except Exception as e:
                    failures.append(f"{pdbid} {source} report refresh: {e}")
        elif selected:
            if args.rerun_theta:
                selected = [pdbid for pdbid in selected if rerun_theta(pdbid, source, failures)]
            try:
                run(selected, args.methods, not args.no_subgraphs, args.jobs, source,
                    theta_subgraphs=args.theta_subgraphs)
            except Exception as e:
                failures.append(f"{source}: {e}")
    if ex is not None:
        ex.shutdown()
    try:
        write_summary_report(sources)
    except Exception as e:
        failures.append(f"summary report: {e}")
    if failures:
        sys.exit('\n'.join(failures))
    _log("done")


if __name__ == "__main__":
    main()
