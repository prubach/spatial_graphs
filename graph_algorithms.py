"""Graph search, obstruction, and knot-analysis algorithms."""

import logging
import multiprocessing as mp
import os
import random
import re
import threading
import time

import networkx as nx
import topoly as tp
from topoly.params import OutputType
from ogdf_python import *

# ogdf_python loads cppyy, which installs ROOT's crash handlers for SIGSEGV/SIGABRT/...: after a crash in
# native code they fork a backtrace dumper, juggle file descriptors and let the process run on with a
# corrupted heap (sockets of other threads get "Bad file descriptor", memory grows, malloc aborts later).
# Restore the default handlers so a native crash fails fast instead.
try:
    cppyy.gbl.gSystem.ResetSignals()
except Exception as _e:
    logging.getLogger(__name__).warning('Could not reset cppyy signal handlers: %s', _e)

def create_graph(seed=42,n_cliques=5,n_bicliques=6,n_random_edges=10):
    random.seed(seed)
    G=nx.Graph()
    nxt=0
    def new_nodes(n):
        nonlocal nxt
        r=list(range(nxt,nxt+n)); nxt+=n; return r
    cliques=[]
    shared=new_nodes(3)
    for i in range(n_cliques):
        clique=shared+new_nodes(2) if i==0 else random.sample(cliques[-1],3)+new_nodes(2)
        cliques.append(clique)
        for a in range(len(clique)):
            for b in range(a+1,len(clique)):
                G.add_edge(clique[a],clique[b])
    for _ in range(n_bicliques):
        left=random.sample(random.choice(cliques),3)
        right=(random.sample(list(G.nodes()),2)+new_nodes(1)) if random.random()<0.5 else new_nodes(3)
        for u in left:
            for v in right:
                G.add_edge(u,v)
    nodes=list(G.nodes())
    for _ in range(n_random_edges):
        u,v=random.sample(nodes,2); G.add_edge(u,v)
    return G
def find_multiple_kuratowski_subgraphs(graph):
    """Finds distinct Kuratowski subgraphs by breaking found structures."""
    G_copy = graph.copy()
    subgraphs = []

    while True:
        is_planar, certificate = nx.check_planarity(G_copy, counterexample=True)
        if is_planar:
            break
        print("Found a Kuratowski subgraph:")
        nodes = sorted(certificate.nodes(), key=lambda e: int(e))
        print(f'nodes: {nodes}')
        edges = sorted(certificate.edges(), key=lambda e: int(e[0]) * 1000 + int(e[1]))
        print(f'edges: {edges}')

        print("Full graph:")
        nodes = sorted(G_copy.nodes(), key=lambda e: int(e))
        print(f'nodes: {nodes}')
        #edges = sorted(G_copy.edges(), key=lambda e: int(e[0]) * 1000 + int(e[1]))
        edges = G_copy.edges()
        print(f'edges: {edges}')

        #for e in certificate.edges():
        #    print(f'edge: {e}')
        # Save the found subgraph
        subgraphs.append(certificate)
        # Remove an edge from the identified subgraph to force the algorithm
        # to look for a different non-planar structure in the next iteration

        edges_to_remove = list(certificate.edges())
        if edges_to_remove:
            G_copy.remove_edge(*edges_to_remove[0])
        else:
            break
    return subgraphs
def find_multiple_kuratowski_subgraphs_ogdf(graph):
    """Extracts all Kuratowski (K5/K3,3) subdivisions from `graph` using OGDF's
    Boyer-Myrvold planarity test, which finds them all in a single linear-time pass
    instead of repeatedly re-running planarity checks like the networkx-only version."""
    cppinclude("ogdf/planarity/BoyerMyrvold.h")

    G = ogdf.Graph()
    node_to_ogdf = {}
    ogdf_index_to_node = {}
    for node in graph.nodes():
        onode = G.newNode()
        node_to_ogdf[node] = onode
        ogdf_index_to_node[onode.index()] = node
    for u, v in graph.edges():
        G.newEdge(node_to_ogdf[u], node_to_ogdf[v])

    bm = ogdf.BoyerMyrvold()
    kuratowski_list = ogdf.SList[ogdf.KuratowskiWrapper]()
    # embeddingGrade=-1 (doFindUnlimited) extracts every subdivision instead of
    # stopping at the first one; avoidE2Minors=True keeps the results unique.
    is_planar = bm.planarEmbed(G, kuratowski_list, -1, False, False, False, True)
    if is_planar:
        return []

    subgraphs = []
    for wrapper in kuratowski_list:
        sub = nx.Graph()
        for e in wrapper.edgeList:
            u = ogdf_index_to_node[e.source().index()]
            v = ogdf_index_to_node[e.target().index()]
            sub.add_edge(u, v)
        subgraphs.append(sub)
    return subgraphs
def _find_multiple_kuratowski_subgraphs_sage(graph):
    """Finds distinct Kuratowski subgraphs with SageMath's Graph.is_planar(kuratowski=True),
    which returns one subgraph per call, so an edge of each found subgraph is removed before searching again."""
    try:
        from sage.graphs.graph import Graph as SageGraph
    except ImportError as e:
        raise RuntimeError("SageMath is not available in this Python environment (cannot import 'sage')") from e
    G = SageGraph([list(graph.nodes()), list(graph.edges())], format='vertices_and_edges')
    subgraphs = []
    while True:
        planar, cert = G.is_planar(kuratowski=True)
        if planar:
            break
        sub = nx.Graph()
        sub.add_edges_from((u, v) for u, v, *_ in cert.edges(sort=False))
        subgraphs.append(sub)
        G.delete_edge(*next(iter(sub.edges())))
    return subgraphs
def _sage_kuratowski_worker(conn, graph):
    try:
        from sage.all import ZZ
        from sage.graphs.graph import Graph as SageGraph
        import os
        import sys
        # print("Python:", sys.executable)
        # print("Working directory:", os.getcwd())
        # print("PYTHONPATH:", os.environ.get("PYTHONPATH"))
        # print("sys.path:", sys.path)
        conn.send((True, _find_multiple_kuratowski_subgraphs_sage(graph)))
    except Exception as e:
        conn.send((False, str(e)))
    finally:
        conn.close()
def find_multiple_kuratowski_subgraphs_sage(graph):
    """Run SageMath in a child process, where its signal handlers can be installed."""
    ctx = mp.get_context('fork')
    recv, send = ctx.Pipe(duplex=False)
    proc = ctx.Process(target=_sage_kuratowski_worker, args=(send, graph), daemon=True)
    try:
        proc.start()
        send.close()
        try:
            succeeded, result = recv.recv()
        except EOFError as e:
            raise RuntimeError(f"SageMath worker crashed (exit code {proc.exitcode})") from e
        if not succeeded:
            raise RuntimeError(f"SageMath worker failed: {result}")
        return result
    finally:
        send.close()
        if proc.is_alive():
            proc.kill()
        proc.join()
        recv.close()
def kuratowski_subgraph_type(subgraph):
    """Identify a Kuratowski subdivision by suppressing its degree-2 path vertices."""
    branch_nodes = {node for node, degree in subgraph.degree() if degree != 2}
    if not branch_nodes:
        return "unknown Kuratowski type"

    core = nx.Graph()
    core.add_nodes_from(branch_nodes)
    visited_edges = set()
    for start in branch_nodes:
        for neighbor in subgraph.neighbors(start):
            first_edge = frozenset((start, neighbor))
            if first_edge in visited_edges:
                continue
            visited_edges.add(first_edge)
            previous, current = start, neighbor
            while current not in branch_nodes:
                next_nodes = [node for node in subgraph.neighbors(current) if node != previous]
                if len(next_nodes) != 1:
                    break
                following = next_nodes[0]
                visited_edges.add(frozenset((current, following)))
                previous, current = current, following
            if current in branch_nodes:
                core.add_edge(start, current)

    if nx.is_isomorphic(core, nx.complete_graph(5)):
        return "K_5 subdivision (implies a K_5 minor)"
    if nx.is_isomorphic(core, nx.complete_bipartite_graph(3, 3)):
        return "K_3,3 subdivision (implies a K_3,3 minor)"
    return "unknown Kuratowski type"
def _find_k5_minor(graph, deadline, seen, witness=False):
    """Search `graph` for a K_5 minor by exhaustive edge contraction (after removing degree <=1 vertices and
    suppressing degree-2 ones, which preserve K_5 minors). Every reduced vertex keeps the original tree edges
    of its branch set and every reduced edge the original edges of the path realizing it, so a hit can be
    mapped back. Returns the list of original edges of the minor model, or None."""
    adj = {u: {v: [(u, v)] for v in graph[u]} for u in graph}
    tree = {u: [] for u in graph}

    def rec(adj, tree):
        if time.monotonic() > deadline:
            raise TimeoutError
        adj = {u: dict(nb) for u, nb in adj.items()}
        tree = dict(tree)
        changed = True
        while changed:
            changed = False
            for n in list(adj):
                nb = adj[n]
                if len(nb) <= 1:
                    for m in nb:
                        del adj[m][n]
                    del adj[n]
                    changed = True
                elif len(nb) == 2:
                    (a, la), (b, lb) = nb.items()
                    del adj[a][n], adj[b][n], adj[n]
                    if b not in adj[a]:
                        adj[a][b] = adj[b][a] = la + lb + tree[n]
                    changed = True
        n_v = len(adj)
        if n_v < 5 or sum(map(len, adj.values())) < 20:
            return None
        if n_v == 5:
            if witness and all(len(nb) == 4 for nb in adj.values()):
                return adj, {n: tree[n] for n in adj}
            return [e for u in adj for v in adj[u] if u < v for e in adj[u][v]] + [e for t in tree.values() for e in t] \
                if all(len(nb) == 4 for nb in adj.values()) else None
        key = frozenset(frozenset((u, v)) for u in adj for v in adj[u])
        if key in seen:
            return None
        seen.add(key)
        for u in list(adj):
            for v in list(adj[u]):
                if not (u < v):
                    continue
                h = {x: dict(nb) for x, nb in adj.items()}
                t = dict(tree)
                t[u] = t[u] + t[v] + h[u][v]
                del t[v]
                for w, lab in h[v].items():
                    del h[w][v]
                    if w != u and w not in h[u]:
                        h[u][w] = h[w][u] = lab
                del h[v]
                res = rec(h, t)
                if res:
                    return res
        return None

    return rec(adj, tree)


def _contracted_k5(graph, witness, node_pos_3d=None):
    """Build a K5 with polyline edges from a contraction witness.

    Branch vertices are represented by their surviving original vertex. An incident
    edge is moved to that vertex by replacing its endpoint; its remaining path
    vertices retain their original positions.
    """
    adj, trees = witness
    positions = node_pos_3d
    if positions is None and any(graph.nodes[n].get('coords') is None for n in graph):
        positions = nx.spring_layout(graph, dim=3, seed=1)

    def coords(node):
        value = positions.get(node) if positions is not None else graph.nodes[node].get('coords')
        if value is None or len(value) != 3:
            raise ValueError(f"Missing 3D coordinates for K_5 vertex {node}")
        return [float(x) for x in value]

    roots = list(adj)
    branches = {}
    for root in roots:
        tree = nx.Graph()
        tree.add_node(root)
        tree.add_edges_from(trees[root])
        branches[root] = set(tree)
    result = nx.Graph(kind='contracted K_5 minor', contraction='endpoint replacement')
    result.graph['k5_branch_trees'] = {root: list(trees[root]) for root in roots}
    result.graph['k5_source_paths'] = {}
    for root in roots:
        result.add_node(root, coords=coords(root),
                        branch_set=list(branches[root]))
    source_edges = set()
    for root in roots:
        source_edges.update(frozenset(e) for e in trees[root])
    for i, u in enumerate(roots):
        for v in roots[i + 1:]:
            path_graph = nx.Graph()
            path_graph.add_edges_from(adj[u][v])
            starts = branches[u] & set(path_graph)
            ends = branches[v] & set(path_graph)
            paths = [nx.shortest_path(path_graph, a, b) for a in sorted(starts, key=str) for b in sorted(ends, key=str)
                     if nx.has_path(path_graph, a, b)]
            if not paths:
                raise ValueError("Invalid K_5 contraction witness: missing connecting path")
            path = min(paths, key=len)
            points = [coords(n) for n in path[1:-1]]
            original_edges = list(zip(path, path[1:]))
            source_edges.update(frozenset(e) for e in original_edges)
            result.graph['k5_source_paths'][frozenset((u, v))] = (u, v, path)
            result.add_edge(u, v, points=points, source_edges=original_edges)
    result.graph['source_edges'] = sorted((tuple(sorted(e, key=str)) for e in source_edges),
                                          key=lambda e: tuple(map(str, e)))
    source = nx.Graph()
    source.add_edges_from(result.graph['source_edges'])
    nx.set_node_attributes(source, {n: coords(n) for n in source}, 'coords')
    result.graph['k5_source_graph'] = source
    return result


def _original_k5_cycle(graph, cycle):
    """Lift a contracted cycle through the original connecting paths and branch trees."""
    roots = graph.graph['k5_branch_trees']
    hubs = [n for n in cycle if n in roots]
    if len(hubs) < 3 or len(set(hubs)) != len(hubs):
        raise ValueError("Contracted cycle does not have distinct K_5 branch vertices")
    paths = []
    for u, v in zip(hubs, hubs[1:] + hubs[:1]):
        start, end, path = graph.graph['k5_source_paths'][frozenset((u, v))]
        paths.append(list(path) if (start, end) == (u, v) else list(reversed(path)))
    original = []
    for i, root in enumerate(hubs):
        branch = nx.Graph()
        branch.add_node(root)
        branch.add_edges_from(roots[root])
        tree_path = nx.shortest_path(branch, paths[i - 1][-1], paths[i][0])
        original.extend(tree_path[:-1])
        original.extend(paths[i][:-1])
    source = graph.graph['k5_source_graph']
    if len(original) < 3 or len(set(original)) != len(original) or any(
            not source.has_edge(u, v) for u, v in zip(original, original[1:] + original[:1])):
        raise ValueError("Cannot map contracted cycle to a simple original cycle")
    return original


def expand_k5_embedding(graph):
    """Expand edge polylines into unlabelled degree-2 points for analysis and drawing."""
    if graph.graph.get('kind') != 'contracted K_5 minor' or graph.graph.get('k5_expanded'):
        return graph
    expanded = nx.Graph(**graph.graph)
    expanded.graph['strict_homfly'] = True
    expanded.graph['k5_expanded'] = True
    expanded.add_nodes_from((n, dict(data)) for n, data in graph.nodes(data=True))
    for edge_index, (u, v, data) in enumerate(graph.edges(data=True)):
        path = [u]
        for i, point in enumerate(data.get('points', [])):
            node = ('__k5_bend__', edge_index, i)
            if node in graph:
                raise ValueError("K_5 bend identifier conflicts with a graph vertex")
            expanded.add_node(node, coords=point, k5_bend=True)
            path.append(node)
        path.append(v)
        for a, b in zip(path, path[1:]):
            expanded.add_edge(a, b, source_edges=data.get('source_edges', []))
    return expanded


def validate_k5_embedding(graph):
    """Reject collapsed or intersecting polygonal edges, which do not define an embedding."""
    import numpy as np
    expanded = expand_k5_embedding(graph)
    hubs = {n for n in expanded if expanded.degree(n) == 4}
    if (len(hubs) != 5 or any(expanded.degree(n) not in (2, 4) for n in expanded)
            or not nx.is_connected(expanded)):
        raise ValueError("Contracted embedding is not a subdivision of K_5")
    core = nx.Graph()
    core.add_nodes_from(hubs)
    for hub in hubs:
        for neighbor in expanded.neighbors(hub):
            previous, current = hub, neighbor
            visited = {hub}
            while current not in hubs:
                if current in visited:
                    raise ValueError("Contracted embedding contains a closed edge path")
                visited.add(current)
                previous, current = current, next(n for n in expanded.neighbors(current) if n != previous)
            if current == hub:
                raise ValueError("Contracted embedding contains a loop")
            core.add_edge(hub, current)
    if core.number_of_edges() != 10:
        raise ValueError("Contracted embedding is not a subdivision of K_5")
    segments = [(u, v, np.asarray(expanded.nodes[u]['coords'], dtype=float),
                 np.asarray(expanded.nodes[v]['coords'], dtype=float))
                for u, v in expanded.edges()]
    coords = np.array([expanded.nodes[n]['coords'] for n in expanded], dtype=float)
    if not np.isfinite(coords).all():
        raise ValueError("K_5 embedding has non-finite coordinates")
    tolerance = max(float(np.ptp(coords, axis=0).max()), 1.0) * 1e-8
    for i, (u, v, p, q) in enumerate(segments):
        d = q - p
        a = float(d @ d)
        if a <= tolerance ** 2:
            raise ValueError("K_5 contraction produced a zero-length edge segment")
        for x, y, r, s in segments[:i]:
            e = s - r
            c = float(e @ e)
            if c <= tolerance ** 2:
                raise ValueError("K_5 contraction produced a zero-length edge segment")
            shared = {u, v} & {x, y}
            if shared:
                common = next(iter(shared))
                p0 = np.asarray(expanded.nodes[common]['coords'], dtype=float)
                a1 = (q if u == common else p) - p0
                a2 = (s if x == common else r) - p0
                if np.linalg.norm(np.cross(a1, a2)) <= tolerance * max(np.linalg.norm(a1), np.linalg.norm(a2)) and a1 @ a2 > 0:
                    raise ValueError("K_5 contraction produced overlapping edge segments")
                continue
            # Closest points on two closed segments, including parallel cases.
            w = p - r
            b, d0, e0 = float(d @ e), float(d @ w), float(e @ w)
            denom = a * c - b * b
            candidates = [(0.0, max(0.0, min(1.0, e0 / c))),
                          (1.0, max(0.0, min(1.0, (e0 + b) / c))),
                          (max(0.0, min(1.0, -d0 / a)), 0.0),
                          (max(0.0, min(1.0, (b - d0) / a)), 1.0)]
            if denom > 1e-15 * a * c:
                t, z = (b * e0 - c * d0) / denom, (a * e0 - b * d0) / denom
                if 0 <= t <= 1 and 0 <= z <= 1:
                    candidates.append((t, z))
            if min(np.linalg.norm(w + t * d - z * e) for t, z in candidates) <= tolerance:
                raise ValueError("K_5 contraction produced intersecting edge segments")


def find_contracted_k5_minors(graph, node_pos_3d=None, max_results=20, time_limit=60):
    """Find contracted K5 embeddings using the existing edge-deletion search."""
    work = nx.Graph(graph)
    deadline = time.monotonic() + time_limit
    results = []
    try:
        while max_results is None or len(results) < max_results:
            hit = None
            for comp in nx.biconnected_components(work):
                if len(comp) >= 5:
                    hit = _find_k5_minor(work.subgraph(comp), deadline, set(), witness=True)
                    if hit:
                        break
            if not hit:
                break
            model = _contracted_k5(graph, hit, node_pos_3d)
            validate_k5_embedding(model)
            results.append(model)
            source_edges = model.graph['source_edges']
            if not source_edges:
                raise ValueError("K_5 contraction witness has no original edges")
            work.remove_edge(*source_edges[0])
    except TimeoutError as e:
        raise TimeoutError(f'Contracted K_5 search timed out after {time_limit}s; results are incomplete') from e
    return results
def find_k5_minors(graph, max_results=20, time_limit=60, raise_on_timeout=False):
    """Return up to `max_results` subgraphs, each a K_5 minor model (5 connected branch sets plus the 10 edges
    joining them). After each hit one edge of the model is deleted so the next search finds a different one."""
    work = nx.Graph(graph)
    deadline = time.monotonic() + time_limit
    negative = set()
    results = []
    try:
        while max_results is None or len(results) < max_results:
            hit = None
            for comp in nx.biconnected_components(work):
                if len(comp) < 5:
                    continue
                sub = work.subgraph(comp)
                key = frozenset(frozenset(e) for e in sub.edges())
                if key in negative:
                    continue
                hit = _find_k5_minor(sub, deadline, set())
                if hit:
                    break
                negative.add(key)
            if not hit:
                break
            model = nx.Graph(hit)
            # contracted branch sets can keep dangling tree edges that no K_5 edge uses
            leaves = [n for n in model if model.degree(n) <= 1]
            while leaves:
                model.remove_nodes_from(leaves)
                leaves = [n for n in model if model.degree(n) <= 1]
            model.graph['kind'] = 'K_5 minor'
            results.append(model)
            work.remove_edge(*hit[0])
    except TimeoutError:
        if raise_on_timeout:
            raise
        log.warning('K_5 minor search stopped after %ss; %d found', time_limit, len(results))
    return results
def enumerate_k33_subdivisions(graph, must_contain=None, limit=100000):
    """All K_3,3 subdivisions of `graph` (OGDF/SageMath only report a few), as nx graphs.
    Each biconnected component is reduced to its topological core (chains of degree-2 nodes become single
    edges); a K_3,3 subdivision is what is left after deleting cyclomatic-4 core edges and pruning.
    `must_contain` (iterable of node pairs) keeps only subdivisions containing all those edges."""
    import time
    from itertools import combinations
    from math import comb
    required = {frozenset(e) for e in (must_contain or ())}
    results, unique = [], set()
    for block in nx.biconnected_components(graph):
        if len(block) < 6:
            continue
        H = graph.subgraph(block)
        branch = {n for n in H if H.degree(n) >= 3}
        if len(branch) < 6:
            continue
        chains, seen = [], set()
        for b in branch:
            for nb in H.neighbors(b):
                if frozenset((b, nb)) in seen:
                    continue
                path, prev, cur = [b, nb], b, nb
                while cur not in branch:
                    nxt = [x for x in H.neighbors(cur) if x != prev][0]
                    path.append(nxt)
                    prev, cur = cur, nxt
                for a, c in zip(path, path[1:]):
                    seen.add(frozenset((a, c)))
                chains.append((path[0], path[-1], path))
        if len(chains) - len(branch) + 1 < 4:
            continue
        # a chain that holds a required edge can never be deleted
        keep = [i for i, (_, _, path) in enumerate(chains)
                if any(frozenset(e) in required for e in zip(path, path[1:]))]
        deletable = [i for i in range(len(chains)) if i not in keep]
        r = len(chains) - len(branch) + 1 - 4
        total = comb(len(deletable), r)
        if total > 100000:
            _log(f'  K_3,3 enumeration: {total} edge-removal combinations in a block of {len(block)} nodes')
        last_log = time.time()
        for n_done, removed in enumerate(combinations(deletable, r)):
            if total > 100000 and time.time() - last_log > 10:
                last_log = time.time()
                _log(f'  K_3,3 enumeration: {n_done}/{total} combinations ({len(results)} found)')
            gone = set(removed)
            core = nx.MultiGraph()
            for i, (u, v, _) in enumerate(chains):
                if i not in gone:
                    core.add_edge(u, v, key=i)
            leaves = [n for n in core if core.degree(n) <= 1]
            while leaves:
                core.remove_nodes_from(leaves)
                leaves = [n for n in core if core.degree(n) <= 1]
            degrees = dict(core.degree())
            if (not core or max(degrees.values()) > 3 or sum(1 for d in degrees.values() if d == 3) != 6
                    or not nx.is_connected(core)):
                continue
            # chains were cut at the original branch nodes, so degree-2 ones need suppressing
            sg = nx.Graph()
            for _, _, key in core.edges(keys=True):
                sg.add_edges_from(zip(chains[key][2], chains[key][2][1:]))
            hubs = [n for n in sg if sg.degree(n) == 3]
            simple = nx.Graph()
            for h in hubs:
                for nb in sg.neighbors(h):
                    prev, cur = h, nb
                    while sg.degree(cur) == 2:
                        nxt = [x for x in sg.neighbors(cur) if x != prev][0]
                        prev, cur = cur, nxt
                    simple.add_edge(h, cur)
            if (simple.number_of_nodes() != 6 or simple.number_of_edges() != 9
                    or not nx.is_isomorphic(simple, nx.complete_bipartite_graph(3, 3))):
                continue
            key = frozenset(frozenset(e) for e in sg.edges())
            if key in unique:
                continue
            unique.add(key)
            sg.graph['kind'] = 'K_3,3'
            results.append(sg)
            if len(results) >= limit:
                return results
    return results
def find_knotted_k33_subgraphs(graph, node_pos_3d=None, params=None, limit=100):
    """K_3,3 subdivisions that contain a knotted loop of `graph`, smallest first (at most `limit`).
    OGDF/SageMath report only a few subdivisions, which can all be unknotted, so these are enumerated
    from the knotted loops: a subdivision is knotted when one of its cycles is."""
    found = {}
    loops = find_knotted_loops(graph, node_pos_3d, params=params)
    _log(f'Knotted K_3,3 search: {len(loops)} knotted loops to expand')
    path = _knot_cache_path(graph, node_pos_3d, 500, kind='k33knot', params=params)
    info = _parse_cache_path(path)
    base_key, pdbid = info['cache_key'], info.get('pdbid')
    # Check for a compact final result written by a previous complete run.
    _cached_full = _cache_read(path)
    if _cached_full is not None and 'found' in _cached_full:
        _log(f'Knotted K_3,3 search: returning {len(_cached_full["found"])} cached results')
        by_str = {str(n): n for n in graph.nodes()}
        result = []
        for entry in _cached_full['found']:
            sg = nx.Graph([(by_str[u], by_str[v]) for u, v in entry])
            sg.graph['kind'] = 'K_3,3'
            sg.graph['sources'] = ['knotted loop']
            result.append(sg)
        return result[:limit]
    # Per-loop checkpoint: one DB row per loop avoids accumulating a giant blob.
    stored = _loop_partial_read(base_key, pdbid)
    if not stored:
        stored = (_cached_full or {}).get('loops', {})  # backward-compat with old format
    n_cached = sum(1 for lp in loops if ','.join(sorted(str(n) for n in lp['nodes'])) in stored)
    if n_cached:
        _log(f'Knotted K_3,3 search: resuming, {n_cached}/{len(loops)} loops already in cache')
    by_str = {str(n): n for n in graph.nodes()}
    for i, lp in enumerate(loops):
        key = ','.join(sorted(str(n) for n in lp['nodes']))
        if key in stored:
            subs = [nx.Graph([(by_str[u], by_str[v]) for u, v in edges]) for edges in stored[key]]
            for sg in subs:
                sg.graph['kind'] = 'K_3,3'
        else:
            subs = enumerate_k33_subdivisions(graph, must_contain=loop_edges(lp['nodes']))
            stored[key] = [[[str(u), str(v)] for u, v in sg.edges()] for sg in subs]
            _loop_partial_write(base_key, key, stored[key], pdbid)
        _log(f'Knotted K_3,3 search: loop {i + 1}/{len(loops)} ({len(lp["nodes"])} nodes) -> {len(subs)} K_3,3 subdivisions')
        for sg in subs:
            ek = frozenset(frozenset(e) for e in sg.edges())
            if ek not in found:
                sg.graph['kind'] = 'K_3,3'
                sg.graph['sources'] = ['knotted loop']
                found[ek] = sg
    result = sorted(found.values(), key=lambda g: (g.number_of_nodes(), sorted(map(str, g.nodes()))))[:limit]
    _cache_write(path, dict(params=dict(params or {}, kind='k33knot'),
                            found=[[[str(u), str(v)] for u, v in sg.edges()] for sg in result]))
    _loop_partial_delete(base_key, pdbid)
    return result
def _iter_k5_minors(graph, must_contain=None, limit=1000, deadline=None, strict=False):
    """All minimal K_5 minor models of `graph` (5 branch trees plus the 10 joining edges; cyclomatic number 6)
    that contain every edge of `must_contain`. Each biconnected component is reduced to its core (chains of
    degree-2 nodes become single edges); a model is what is left after deleting cyclomatic-6 core edges and
    pruning. Chains holding a required edge are never deleted, so a long knotted loop leaves few choices."""
    from itertools import combinations
    from math import comb
    required = {frozenset(e) for e in (must_contain or ())}
    count, unique = 0, set()

    _k5_c = None
    try:
        from topoly.topoly_k5enum import k5_enum_filter as _k5_c
    except ImportError:
        pass

    for block in nx.biconnected_components(graph):
        if len(block) < 5:
            continue
        H = graph.subgraph(block)
        if any(e not in {frozenset(x) for x in H.edges()} for e in required) and required:
            continue
        branch = {n for n in H if H.degree(n) >= 3}
        chains, seen = [], set()
        for b in branch:
            for nb in H.neighbors(b):
                if frozenset((b, nb)) in seen:
                    continue
                path, prev, cur = [b, nb], b, nb
                while cur not in branch:
                    nxt = [x for x in H.neighbors(cur) if x != prev][0]
                    path.append(nxt)
                    prev, cur = cur, nxt
                for a, c in zip(path, path[1:]):
                    seen.add(frozenset((a, c)))
                chains.append((path[0], path[-1], path))
        r = len(chains) - len(branch) + 1 - 6
        if r < 0:
            continue
        keep = [i for i, (_, _, path) in enumerate(chains)
                if any(frozenset(e) in required for e in zip(path, path[1:]))]
        deletable = [i for i in range(len(chains)) if i not in keep]
        if r > len(deletable):
            continue
        total = comb(len(deletable), r)
        if total > 100000:
            _log(f'  K_5 enumeration: {total} edge-removal combinations in a block of {len(block)} nodes')

        # Try fast C filter: maps branch nodes to 0-based indices and runs the
        # combination loop + leaf-prune + connectivity check entirely in C.
        # Falls back to the Python loop when the graph exceeds the C limit (64 nodes/chains)
        # or when the extension is unavailable.
        use_c = _k5_c is not None and len(chains) <= 64 and len(branch) <= 64
        if use_c:
            branch_list = sorted(branch, key=str)
            bidx = {n: i for i, n in enumerate(branch_list)}
            cu = [bidx[u] for u, v, _ in chains]
            cv = [bidx[v] for u, v, _ in chains]
            survivors = _k5_c(cu, cv, len(branch_list), deletable, r)
            if survivors is None:
                use_c = False  # fell back due to size

        if use_c:
            for kept_mask in survivors:
                if deadline is not None and time.monotonic() > deadline:
                    raise TimeoutError('K_5 enumeration deadline exceeded')
                kept_indices = [i for i in range(len(chains)) if kept_mask & (1 << i)]
                sg = nx.Graph()
                for i in kept_indices:
                    sg.add_edges_from(zip(chains[i][2], chains[i][2][1:]))
                ek = frozenset(frozenset(e) for e in sg.edges())
                if ek in unique:
                    continue
                unique.add(ek)
                try:
                    hit = _find_k5_minor(sg, min(deadline, time.monotonic() + 60) if deadline else time.monotonic() + 60, set())
                except TimeoutError:
                    if strict or (deadline is not None and time.monotonic() >= deadline):
                        raise
                    continue
                if not hit:
                    continue
                sg.graph['kind'] = 'K_5 minor'
                yield sg
                count += 1
                if limit is not None and count >= limit:
                    return
        else:
            for removed in combinations(deletable, r):
                if deadline is not None and time.monotonic() > deadline:
                    raise TimeoutError('K_5 enumeration deadline exceeded')
                gone = set(removed)
                core = nx.MultiGraph()
                for i, (u, v, _) in enumerate(chains):
                    if i not in gone:
                        core.add_edge(u, v, key=i)
                leaves = [n for n in core if core.degree(n) <= 1]
                while leaves:
                    core.remove_nodes_from(leaves)
                    leaves = [n for n in core if core.degree(n) <= 1]
                if core.number_of_nodes() < 5 or not nx.is_connected(core):
                    continue
                sg = nx.Graph()
                for _, _, key in core.edges(keys=True):
                    sg.add_edges_from(zip(chains[key][2], chains[key][2][1:]))
                ek = frozenset(frozenset(e) for e in sg.edges())
                if ek in unique:
                    continue
                unique.add(ek)
                try:
                    hit = _find_k5_minor(sg, min(deadline, time.monotonic() + 60) if deadline else time.monotonic() + 60, set())
                except TimeoutError:
                    if strict or (deadline is not None and time.monotonic() >= deadline):
                        raise
                    continue
                if not hit:
                    continue
                sg.graph['kind'] = 'K_5 minor'
                yield sg
                count += 1
                if limit is not None and count >= limit:
                    return


def enumerate_k5_minors(graph, must_contain=None, limit=1000, deadline=None):
    return list(_iter_k5_minors(graph, must_contain, limit, deadline))


def find_knotted_k5_minors(graph, node_pos_3d=None, params=None, max_results=None, time_limit=120,
                           raise_on_timeout=False):
    """K_5 minor models that contain a knotted loop of `graph`.
    The models are enumerated from the knotted loops (a model is knotted when one of its cycles is),
    until none remain or the time limit is reached."""
    path = _knot_cache_path(graph, node_pos_3d, 500, kind='k5knot', params=params)
    info = _parse_cache_path(path)
    base_key, pdbid = info['cache_key'], info.get('pdbid')
    by_str = {str(n): n for n in graph.nodes()}
    # Check for a compact final result written by a previous complete run.
    _cached_full = _cache_read(path)
    if _cached_full is not None and 'found' in _cached_full:
        _log(f'Knotted K_5 search: returning {len(_cached_full["found"])} cached results')
        knot_types = _cached_full.get('found_knot_types')
        if knot_types is None:
            knot_types = _derive_k5knot_knot_types(
                _cached_full['found'], base_key, pdbid, graph, node_pos_3d, params)
            if knot_types is not None and len({k for k in knot_types if k}) > 1:
                # Only persist for multi-type structures; single-type re-derivation is O(loops).
                _cached_full['found_knot_types'] = knot_types
                _cache_write(path, _cached_full)
        result = []
        for i, entry in enumerate(_cached_full['found']):
            m = nx.Graph([(by_str[u], by_str[v]) for u, v in entry])
            m.graph['kind'] = 'K_5 minor'
            m.graph['sources'] = ['knotted loop']
            if knot_types and i < len(knot_types) and knot_types[i]:
                m.graph['knotted_loop_knot'] = knot_types[i]
            result.append(m)
        return result
    loops = find_knotted_loops(graph, node_pos_3d, params=params)
    deadline = time.monotonic() + time_limit
    found = {}
    # Per-loop checkpoint: one DB row per loop avoids accumulating a giant blob.
    stored = _loop_partial_read(base_key, pdbid)
    if not stored:
        stored = (_cached_full or {}).get('loops', {})  # backward-compat with old format
    n_cached = sum(1 for lp in loops if ','.join(sorted(str(n) for n in lp['nodes'])) in stored)
    if n_cached:
        _log(f'Knotted K_5 search: resuming, {n_cached}/{len(loops)} loops already in cache')
    try:
        for i, lp in enumerate(loops):
            knot = lp.get('knot', '?')
            key = ','.join(sorted(str(n) for n in lp['nodes']))
            if key in stored:
                models = [nx.Graph([(by_str[u], by_str[v]) for u, v in edges]) for edges in stored[key]]
            else:
                models = enumerate_k5_minors(graph, must_contain=loop_edges(lp['nodes']), deadline=deadline)
                stored[key] = [[[str(u), str(v)] for u, v in m.edges()] for m in models]
                _loop_partial_write(base_key, key, stored[key], pdbid)
            _log(f'Knotted K_5 search: loop {i + 1}/{len(loops)} ({len(lp["nodes"])} nodes) -> {len(models)} K_5 minors')
            for model in models:
                ek = frozenset(frozenset(e) for e in model.edges())
                if ek not in found:
                    model.graph['kind'] = 'K_5 minor'
                    model.graph['sources'] = ['knotted loop']
                    model.graph['knotted_loop_knot'] = knot
                    found[ek] = model
                    if max_results is not None and len(found) >= max_results:
                        raise StopIteration
    except TimeoutError as e:
        if raise_on_timeout:
            raise TimeoutError(
                f'k5knot search timed out after {time_limit}s: {i + 1}/{len(loops)} loops processed, '
                f'{len(found)} K_5 minors found (re-run to continue from cache)'
            ) from e
        log.warning('Knotted K_5 minor search stopped after %ss; %d found', time_limit, len(found))
    except StopIteration:
        pass
    result = sorted(found.values(), key=lambda g: (g.number_of_nodes(), sorted(map(str, g.nodes()))))
    # Write compact final result and clean up per-loop partials.
    _cache_write(path, dict(params=dict(params or {}, kind='k5knot'),
                            found=[[[str(u), str(v)] for u, v in m.edges()] for m in result],
                            found_knot_types=[m.graph.get('knotted_loop_knot') for m in result]))
    _loop_partial_delete(base_key, pdbid)
    return result
class SearchResults(list):
    """A list of search results with non-fatal backend errors."""
    def __init__(self, values=(), warnings=()):
        super().__init__(values)
        self.warnings = list(warnings)


def find_k33_subgraphs(graph):
    """All K_3,3 subdivisions found by OGDF and SageMath, merged and deduplicated by edge set.
    Each subgraph records in graph['sources'] which finder(s) reported it; a finder that fails is skipped."""
    merged = {}
    errors = []
    for key, label, finder in (("ogdf", "OGDF", find_multiple_kuratowski_subgraphs_ogdf),
                               ("sage", "SageMath", find_multiple_kuratowski_subgraphs_sage)):
        try:
            found = finder(graph)
        except Exception as e:
            errors.append(f"{label}: {e}")
            continue
        for sg in found:
            if not kuratowski_subgraph_type(sg).startswith("K_3,3"):
                continue
            edges = frozenset(frozenset(e) for e in sg.edges())
            if edges not in merged:
                sg.graph['kind'] = 'K_3,3'
                sg.graph['sources'] = []
                merged[edges] = sg
            merged[edges].graph['sources'].append(label)
    if len(errors) == 2:
        raise RuntimeError("; ".join(errors))
    return SearchResults(merged.values(), warnings=errors)
def find_obstructions(graph, method="ogdf", **kwargs):
    """Return obstruction subgraphs found by `method`."""
    if method == "k33":
        return find_k33_subgraphs(graph)
    if method == "k5":
        return find_k5_minors(graph, **kwargs)
    if method == "k5contracted":
        return find_contracted_k5_minors(graph, **kwargs)
    if method == "k33knot":
        return find_knotted_k33_subgraphs(graph, **kwargs)
    if method == "k5knot":
        return find_knotted_k5_minors(graph, **kwargs)
    if method == "k5knotcontracted":
        raise ValueError("Contracted knotted K_5 search was removed: contraction does not guarantee topology preservation")
    if method == "sage":
        return find_multiple_kuratowski_subgraphs_sage(graph)
    return find_multiple_kuratowski_subgraphs_ogdf(graph)
def simplify_subgraph_topoly(selected_graph, node_pos_3d=None, method='kmt'):
    """Simplify a subgraph (e.g. Kuratowski subdivision) by generating a Topoly
    Graph object from its 3D arcs and applying its reduce() method."""
    if selected_graph.number_of_edges() == 0:
        return selected_graph.copy()

    # Map reduction method string to topoly ReduceMethod if needed
    reduce_method = method
    if isinstance(method, str):
        from topoly.params import ReduceMethod
        method_upper = method.upper()
        if hasattr(ReduceMethod, method_upper):
            reduce_method = getattr(ReduceMethod, method_upper)

    branch_nodes = [n for n in selected_graph.nodes() if selected_graph.degree(n) != 2]
    visited = set()
    arcs = []
    for u in branch_nodes:
        for v in selected_graph.neighbors(u):
            e = frozenset((u, v))
            if e in visited:
                continue
            visited.add(e)
            path = [u, v]
            curr, prev = v, u
            while selected_graph.degree(curr) == 2 and curr not in branch_nodes:
                nbrs = [n for n in selected_graph.neighbors(curr) if n != prev]
                if not nbrs:
                    break
                nxt = nbrs[0]
                visited.add(frozenset((curr, nxt)))
                path.append(nxt)
                prev, curr = curr, nxt
            arcs.append(path)
    for u, v in selected_graph.edges():
        e = frozenset((u, v))
        if e in visited:
            continue
        visited.add(e)
        path = [u, v]
        curr, prev = v, u
        while curr != u:
            nbrs = [n for n in selected_graph.neighbors(curr) if n != prev]
            if not nbrs:
                break
            nxt = nbrs[0]
            visited.add(frozenset((curr, nxt)))
            path.append(nxt)
            prev, curr = curr, nxt
        arcs.append(path)

    node_to_id = {n: i for i, n in enumerate(selected_graph.nodes())}
    id_to_node = {i: n for n, i in node_to_id.items()}

    arcs_4d = []
    for p in arcs:
        arc = []
        for n in p:
            c = selected_graph.nodes[n].get('coords')
            if c is None and node_pos_3d is not None:
                c = node_pos_3d.get(n)
            if c is None:
                c = (0.0, 0.0, 0.0)
            arc.append([node_to_id[n], float(c[0]), float(c[1]), float(c[2])])
        arcs_4d.append(arc)

    try:
        tp_g = tp.Graph(arcs_4d)
        tp_g.reduce(method=reduce_method)
    except Exception:
        return selected_graph.copy()

    simp_g = nx.Graph(**selected_graph.graph)
    for n in selected_graph.nodes():
        idx = node_to_id[n]
        if idx in tp_g.coordinates:
            c = selected_graph.nodes[n].get('coords')
            if c is None and node_pos_3d is not None:
                c = node_pos_3d.get(n)
            if c is None:
                c = tuple(tp_g.coordinates[idx])
            simp_g.add_node(n, coords=c)
            simp_g.nodes[n].update({k: v for k, v in selected_graph.nodes[n].items() if k != 'coords'})

    for arc in tp_g.arcs:
        for i in range(len(arc) - 1):
            u = id_to_node.get(arc[i])
            v = id_to_node.get(arc[i+1])
            if u is None or v is None or u == v:
                continue
            if selected_graph.has_edge(u, v):
                attrs = dict(selected_graph[u][v])
            else:
                orig_path = None
                for p in arcs:
                    if u in p and v in p:
                        orig_path = p
                        break
                attrs = {}
                if orig_path:
                    iu, iv = orig_path.index(u), orig_path.index(v)
                    if iu > iv:
                        iu, iv = iv, iu
                    sub = orig_path[iu : iv + 1]
                    types = [selected_graph[sub[k]][sub[k+1]].get('type')
                             for k in range(len(sub) - 1)
                             if selected_graph.has_edge(sub[k], sub[k+1])]
                    bridges = [t for t in types if t in ('disulfide', 'covalent', 'ion', 'bridge', 'metalc', 'disulf')]
                    if bridges:
                        attrs['type'] = bridges[0]
                    elif 'side chain' in types:
                        attrs['type'] = 'side chain'
                    elif 'CA' in types:
                        attrs['type'] = 'CA'
                    elif types and types[0] is not None:
                        attrs['type'] = types[0]
                    if 'type' in attrs:
                        attrs['weight'] = 5 if attrs['type'] == 'CA' else 1
            simp_g.add_edge(u, v, **attrs)

    return simp_g
log = logging.getLogger(__name__)
HOMFLY_TIMEOUT = 1200
# HOMFLY runs in separate worker processes (homfly_worker.py): topoly's C code can segfault, is not
# thread-safe and can allocate without bound on some loops. A crash or runaway loop then only costs that
# loop (reported as inconclusive) instead of corrupting the server's heap and file descriptors.
# Memory: every worker is capped at HOMFLY_WORKER_MAX_GB, and the number of workers is chosen so that all
# of them together stay within HOMFLY_MEMORY_BUDGET_GB.
HOMFLY_WORKER_MAX_GB = float(os.environ.get('HOMFLY_WORKER_MAX_GB', 3))
HOMFLY_MEMORY_BUDGET_GB = float(os.environ.get('HOMFLY_MEMORY_BUDGET_GB', 42))
HOMFLY_WORKER_TASKS = 2000  # recycle a worker after this many loops (returns leaked C memory to the OS)
HOMFLY_WORKERS = max(1, min(int(os.environ.get('HOMFLY_WORKERS') or max(1, (os.cpu_count() or 2) - 2)),
                            int(HOMFLY_MEMORY_BUDGET_GB // max(HOMFLY_WORKER_MAX_GB, 0.1))))


class _HomflyWorker:
    """One persistent `homfly_worker.py --serve` process."""
    def __init__(self):
        import subprocess, sys
        env = dict(os.environ, HOMFLY_WORKER_MAX_BYTES=str(int(HOMFLY_WORKER_MAX_GB * 2**30)))
        script = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'homfly_worker.py')
        self.proc = subprocess.Popen([sys.executable, script, '--serve'], stdin=subprocess.PIPE,
                                     stdout=subprocess.PIPE, env=env, close_fds=True)
        self.tasks = 0
        if self.proc.stdout.read(1) != b'R':
            self.close()
            raise RuntimeError('HOMFLY worker failed to start')

    def run(self, chain, tries, timeout):
        """Result of one HOMFLY call; raises RuntimeError if the worker died or timed out."""
        import pickle
        timer = threading.Timer(timeout, self.proc.kill) if timeout else None
        if timer:
            timer.daemon = True
            timer.start()
        try:
            pickle.dump(([[float(c) for c in p] for p in chain], tries), self.proc.stdin)
            self.proc.stdin.flush()
            result = pickle.load(self.proc.stdout)
        except (EOFError, OSError, pickle.UnpicklingError) as e:
            self.close()
            raise RuntimeError(f'HOMFLY worker died (exit code {self.proc.returncode})') from e
        finally:
            if timer:
                timer.cancel()
        self.tasks += 1
        return result

    def close(self):
        for f in (self.proc.stdin, self.proc.stdout):
            try:
                f.close()
            except OSError:
                pass
        if self.proc.poll() is None:
            self.proc.kill()
        self.proc.wait()


class _HomflyPool:
    """Bounded set of HOMFLY worker processes shared by all threads of the app."""
    def __init__(self, size):
        import queue
        self.slots = queue.Queue()
        for _ in range(size):
            self.slots.put(None)  # workers start lazily

    def run(self, chain, tries, timeout=HOMFLY_TIMEOUT):
        worker = self.slots.get()
        try:
            if worker is None:
                worker = _HomflyWorker()
            try:
                return worker.run(chain, tries, timeout)
            except RuntimeError as e:
                worker = None
                log.warning('HOMFLY of a %d-point loop failed in its worker process: %s', len(chain), e)
                return None
        finally:
            if worker is not None and worker.tasks >= HOMFLY_WORKER_TASKS:
                worker.close()
                worker = None
            self.slots.put(worker)


_homfly_pool = None
_homfly_pool_lock = threading.Lock()


def _isolated_homfly(chain, tries=None):
    """HOMFLY of a closed chain as {knot: probability}, or None if it failed, computed in a worker
    process. Safe to call from many threads: at most HOMFLY_WORKERS loops are computed at once."""
    global _homfly_pool
    if _homfly_pool is None:
        with _homfly_pool_lock:
            if _homfly_pool is None:
                _homfly_pool = _HomflyPool(HOMFLY_WORKERS)
    return _homfly_pool.run(chain, tries or 500)
def _evaluate_subgraph_knot_worker(arcs_4d, node_coords_list, tries=500):
    loops = []
    try:
        tp_g = tp.Graph(arcs_4d)
        loops = list(tp_g.find_loops(output_type=OutputType.XYZ, arc_bridges=0))
    except Exception as e:
        log.warning(f"Failed to find loops via topoly: {e}")

    if not loops and node_coords_list:
        if len(node_coords_list) >= 3:
            try:
                res = _isolated_homfly(node_coords_list, tries)
                if res is None:
                    return '0_1', 1.0
                non_trivial = {k: v for k, v in res.items() if k not in ('0_1', 'TMC')}
                if non_trivial:
                    best_k = max(non_trivial, key=non_trivial.get)
                    return best_k, float(non_trivial[best_k])
                return '0_1', float(res.get('0_1', 1.0))
            except Exception:
                pass
        return '0_1', 1.0

    all_knots = []
    max_unknot_prob = 0.0
    for lp in loops:
        try:
            res = _isolated_homfly(lp, tries)
            if res is None:
                continue
            max_unknot_prob = max(max_unknot_prob, float(res.get('0_1', 0.0)))
            for k, prob in res.items():
                if k not in ('0_1', 'TMC') and prob > 0:
                    all_knots.append((k, float(prob)))
        except Exception as e:
            pass

    if all_knots:
        best_knot = max(all_knots, key=lambda x: x[1])
        return best_knot[0], best_knot[1]
    return '0_1', max_unknot_prob if max_unknot_prob > 0 else 1.0
def _parse_nxyz_loop(text):
    ids, coords = [], []
    for line in text.strip().splitlines():
        parts = line.split()
        if len(parts) == 4:
            ids.append(int(parts[0]))
            coords.append([float(parts[1]), float(parts[2]), float(parts[3])])
    return ids, coords
def classify_homfly(res, max_unknot=0.5, min_knot=0.48):
    """Return (knot_type, knot_prob, unknot_prob) if the HOMFLY result is knotted, else None."""
    if not res:
        return None
    unknot = float(res.get('0_1', 0.0))
    knots = {k: float(v) for k, v in res.items() if k not in ('0_1', 'TMC')}
    if not knots:
        return None
    best = max(knots, key=knots.get)
    if unknot < max_unknot and knots[best] >= min_knot:
        return best, knots[best], unknot
    return None


def _checked_homfly_label(result, description):
    verdict = classify_homfly(result)
    if verdict is not None:
        return verdict[0]
    if result and float(result.get('0_1', 0.0)) >= 0.5:
        return '0_1'
    raise RuntimeError(f"HOMFLY failed or was inconclusive for {description}")


def _compare_knot_labels(contracted, original):
    if contracted == original:
        return 'same' if contracted == '0_1' or contracted[0] in '+-' else 'handedness unknown'
    if contracted.lstrip('+-') == original.lstrip('+-') and (
            contracted[0] not in '+-' or original[0] not in '+-'):
        return 'handedness unknown'
    return 'different'


KNOT_CACHE_DIR = os.environ.get('KNOT_CACHE_DIR', os.path.join(os.path.dirname(os.path.abspath(__file__)), 'knot_cache'))

# --- SQLite-backed cache for theta classifications (replaces 200k+ individual JSON files) ---

_theta_db_local = threading.local()

def _theta_db():
    """Return a per-thread SQLite connection to theta_cache.db (opened lazily, WAL mode)."""
    import sqlite3, atexit
    db_path = os.path.join(KNOT_CACHE_DIR, 'theta_cache.db')
    if getattr(_theta_db_local, 'path', None) != db_path:
        # KNOT_CACHE_DIR changed (tests, tools): never keep using another directory's DB.
        _theta_db_local.conn = None
    if getattr(_theta_db_local, 'conn', None) is None:
        os.makedirs(KNOT_CACHE_DIR, exist_ok=True)
        conn = sqlite3.connect(db_path, timeout=30, check_same_thread=False)
        conn.execute("PRAGMA journal_mode=WAL")
        conn.execute("PRAGMA synchronous=NORMAL")
        conn.execute("CREATE TABLE IF NOT EXISTS theta_cache (key TEXT PRIMARY KEY, value TEXT NOT NULL)")
        conn.execute("""CREATE TABLE IF NOT EXISTS theta_results (
            search_hash TEXT NOT NULL,
            entry_idx   INTEGER NOT NULL,
            entry_json  TEXT NOT NULL,
            PRIMARY KEY (search_hash, entry_idx)
        )""")
        conn.execute("""CREATE TABLE IF NOT EXISTS theta_search_meta (
            search_hash   TEXT PRIMARY KEY,
            warnings_json TEXT NOT NULL DEFAULT '[]',
            examined      INTEGER NOT NULL DEFAULT 0
        )""")
        conn.commit()
        atexit.register(conn.close)
        _theta_db_local.conn = conn
        _theta_db_local.path = db_path
    return _theta_db_local.conn

def _theta_db_read(key):
    import json as _j
    try:
        row = _theta_db().execute("SELECT value FROM theta_cache WHERE key=?", (key,)).fetchone()
        return _j.loads(row[0]) if row else None
    except Exception:
        return None

def _theta_db_write(key, data, replace=False):
    """Store a theta cache entry; an existing entry is kept unless replace (e.g. a recomputed classification)."""
    import json as _j
    try:
        _theta_db().execute(f"INSERT OR {'REPLACE' if replace else 'IGNORE'} INTO theta_cache (key, value) VALUES (?, ?)",
                            (key, _j.dumps(data, separators=(',', ':'), allow_nan=False)))
        _theta_db().commit()
    except Exception as e:
        logging.warning("Failed to write theta DB entry %s: %s", key[:16], e)

def _theta_db_migrate():
    """Import all theta_classification_*.json files into theta_cache.db and delete them.
    Returns the number of entries imported."""
    import glob, re, json as _j
    files = glob.glob(os.path.join(KNOT_CACHE_DIR, 'theta_classification_*.json'))
    if not files:
        return 0
    conn = _theta_db()
    total = len(files)
    migrated = 0
    for i, path in enumerate(files):
        m = re.match(r'^theta_classification_([0-9a-f]{64})\.json$', os.path.basename(path))
        if not m:
            continue
        key = m.group(1)
        try:
            with open(path) as f:
                data = _j.load(f)
            conn.execute("INSERT OR IGNORE INTO theta_cache (key, value) VALUES (?, ?)",
                         (key, _j.dumps(data, separators=(',', ':'), allow_nan=False)))
            migrated += 1
        except (OSError, ValueError):
            pass
        if (i + 1) % 5000 == 0:
            conn.commit()
            _log(f"theta_cache: migrated {i + 1}/{total}...")
    conn.commit()
    for path in files:
        try:
            os.remove(path)
        except OSError:
            pass
    return migrated
# --- Per-structure SQLite cache (replaces per-graph JSON files) ---

_struct_db_local = threading.local()

def _struct_db(pdbid):
    """Return a per-thread SQLite connection to knot_cache/{pdbid}/{pdbid}.db (WAL mode)."""
    import sqlite3, atexit
    conns = getattr(_struct_db_local, 'conns', None)
    if conns is None:
        _struct_db_local.conns = {}
        conns = _struct_db_local.conns
    db_dir = os.path.join(KNOT_CACHE_DIR, pdbid)
    db_path = os.path.join(db_dir, f'{pdbid}.db')
    # Keyed by path, not pdbid: a changed KNOT_CACHE_DIR (tests, tools) must not reuse another DB.
    if db_path not in conns:
        os.makedirs(db_dir, exist_ok=True)
        conn = sqlite3.connect(db_path, timeout=30, check_same_thread=False)
        conn.execute("PRAGMA journal_mode=WAL")
        conn.execute("PRAGMA synchronous=NORMAL")
        conn.execute("""
            CREATE TABLE IF NOT EXISTS results (
                cache_key    TEXT PRIMARY KEY,
                chain        TEXT NOT NULL DEFAULT '',
                source       TEXT NOT NULL DEFAULT '',
                within_type  TEXT NOT NULL DEFAULT '',
                subgraph_idx INTEGER,
                nodes_count  INTEGER NOT NULL DEFAULT 0,
                knotted      INTEGER NOT NULL DEFAULT 0,
                computed_at  REAL NOT NULL DEFAULT 0,
                data_json    TEXT NOT NULL
            )
        """)
        conn.execute(
            "CREATE INDEX IF NOT EXISTS idx_within ON results(chain, source, within_type, subgraph_idx)"
        )
        conn.execute(
            "CREATE INDEX IF NOT EXISTS idx_knotted ON results(within_type, knotted) WHERE knotted=1"
        )
        conn.execute("""
            CREATE TABLE IF NOT EXISTS partials (
                cache_key     TEXT PRIMARY KEY,
                chain         TEXT NOT NULL DEFAULT '',
                within_type   TEXT NOT NULL DEFAULT '',
                subgraph_idx  INTEGER,
                analyzed_json TEXT NOT NULL,
                updated_at    REAL NOT NULL DEFAULT 0,
                pid           INTEGER
            )
        """)
        conn.commit()
        atexit.register(conn.close)
        conns[db_path] = conn
    return conns[db_path]

def _parse_cache_path(path):
    """Parse a path produced by _knot_cache_path into structured metadata.
    Returns a dict: pdbid, chain, source, within_type, subgraph_idx, nodes_count, cache_key."""
    stem = os.path.splitext(os.path.basename(path))[0]
    parts = stem.split('_')
    if len(parts) != 7:
        return dict(pdbid=None, chain='', source='', within_type='',
                    subgraph_idx=None, nodes_count=0, cache_key=stem)
    pdbid, chain, source, within_type = parts[0], parts[1], parts[2], parts[3]
    idx_str, nodes_str = parts[4], parts[5]
    subgraph_idx = None if idx_str == '-' else (int(idx_str) if idx_str.lstrip('-').isdigit() else None)
    nodes_count = int(nodes_str[:-1]) if nodes_str.endswith('n') and nodes_str[:-1].isdigit() else 0
    return dict(pdbid=pdbid, chain=chain, source=source, within_type=within_type,
                subgraph_idx=subgraph_idx, nodes_count=nodes_count, cache_key=stem)

def _knotted_from_data(data):
    """Compute the knotted flag for the results table from a cache data dict."""
    found = data.get('found')
    if isinstance(found, list):
        return int(bool(found))
    loops = data.get('loops')
    if isinstance(loops, list):
        return int(bool(loops))
    if isinstance(loops, dict):
        return int(any(bool(v) for v in loops.values()))
    knot_type = data.get('knot_type')
    return int(knot_type not in ('0_1',)) if knot_type is not None else 0

def _cache_write_raw(info, data):
    """Write a data dict into the per-structure DB (raises on failure)."""
    import json as _j, time as _t
    pdbid = info.get('pdbid')
    if not pdbid:
        raise ValueError('No pdbid in cache path info')
    db = _struct_db(pdbid)
    db.execute("""
        INSERT OR REPLACE INTO results
        (cache_key, chain, source, within_type, subgraph_idx, nodes_count, knotted, computed_at, data_json)
        VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)
    """, (
        info['cache_key'],
        info.get('chain') or '',
        info.get('source') or '',
        info.get('within_type') or '',
        info.get('subgraph_idx'),
        info.get('nodes_count') or 0,
        _knotted_from_data(data),
        _t.time(),
        _j.dumps(data, separators=(',', ':'), allow_nan=False),
    ))
    db.commit()

def _cache_read(path):
    """Read a cache entry from the per-structure DB; lazily migrates a JSON hit into the DB.
    Returns the deserialized dict or None on a cache miss."""
    import json as _j
    info = _parse_cache_path(path)
    pdbid = info.get('pdbid')
    if pdbid:
        try:
            row = _struct_db(pdbid).execute(
                "SELECT data_json FROM results WHERE cache_key=?", (info['cache_key'],)
            ).fetchone()
            if row:
                return _j.loads(row[0])
        except Exception:
            pass
    data = _read_json(path)
    if data is not None and pdbid:
        try:
            _cache_write_raw(info, data)
            os.remove(path)
        except Exception:
            pass
    return data

def _cache_write(path, data):
    """Write a cache entry to the per-structure DB (logs a warning on failure)."""
    info = _parse_cache_path(path)
    try:
        _cache_write_raw(info, data)
    except Exception as e:
        logging.warning('Could not write cache for %s: %s', info.get('cache_key', path), e)

def _derive_k5knot_knot_types(found_edges, base_key, pdbid, graph, node_pos_3d, params):
    """Derive knot types for existing compact-cache models using find_knotted_loops (+ per-loop partials
    for multi-type structures). Returns a parallel list of knot-type strings, or None if unavailable."""
    loops = find_knotted_loops(graph, node_pos_3d, params=params)
    if not loops:
        return None
    all_knots = {lp.get('knot', '?') for lp in loops}
    if len(all_knots) == 1:
        # Fast path: every knotted loop has the same type — no edge-set matching needed.
        return [next(iter(all_knots))] * len(found_edges)
    # Multi-type: match each compact-cache model to the first loop that produced it.
    stored = _loop_partial_read(base_key, pdbid)
    if not stored:
        return None
    found_set_to_pos = {}
    for i, edges in enumerate(found_edges):
        ek = frozenset(frozenset(e) for e in edges)
        found_set_to_pos[ek] = i
    result = [None] * len(found_edges)
    assigned = 0
    for lp in loops:
        if assigned >= len(found_edges):
            break
        knot = lp.get('knot', '?')
        key = ','.join(sorted(str(n) for n in lp['nodes']))
        if key not in stored:
            continue
        for edges in stored[key]:
            ek = frozenset(frozenset(e) for e in edges)
            pos = found_set_to_pos.get(ek)
            if pos is not None and result[pos] is None:
                result[pos] = knot
                assigned += 1
    _log(f'Knotted K_5 search: derived knot types for {assigned}/{len(found_edges)} cached models')
    return result


def _loop_partial_read(base_key, pdbid):
    """Read all per-loop minor/subdivision checkpoint rows from the partials table.
    Returns a dict {loop_key: edge_list_of_lists} assembled from rows written by
    _loop_partial_write; empty dict if none exist."""
    import json as _j
    if not pdbid:
        return {}
    prefix = base_key + ':loop:'
    try:
        rows = _struct_db(pdbid).execute(
            "SELECT analyzed_json FROM partials WHERE cache_key LIKE ?", (prefix + '%',)
        ).fetchall()
        result = {}
        for (js,) in rows:
            result.update(_j.loads(js))
        return result
    except Exception:
        return {}

def _loop_partial_write(base_key, loop_key, minors, pdbid):
    """Write one loop's minor/subdivision list to the partials table as a small independent row.
    Each row stores only that one loop's data, so the blob stays bounded regardless of the
    total number of loops processed."""
    import json as _j, hashlib, time as _t
    if not pdbid:
        return
    h = hashlib.md5(loop_key.encode()).hexdigest()[:16]
    pk = base_key + ':loop:' + h
    try:
        db = _struct_db(pdbid)
        db.execute(
            "INSERT OR REPLACE INTO partials (cache_key, analyzed_json, updated_at, pid) VALUES (?, ?, ?, ?)",
            (pk, _j.dumps({loop_key: minors}, separators=(',', ':'), allow_nan=False),
             _t.time(), os.getpid()),
        )
        db.commit()
    except Exception as e:
        logging.warning('Could not write loop partial %s: %s', pk[:24], e)

def _loop_partial_delete(base_key, pdbid):
    """Remove all per-loop checkpoint rows for base_key from the partials table."""
    if not pdbid:
        return
    try:
        db = _struct_db(pdbid)
        db.execute("DELETE FROM partials WHERE cache_key LIKE ?", (base_key + ':loop:%',))
        db.commit()
    except Exception:
        pass

def _partial_read(partial_path):
    """Read partial analysis state from the per-structure DB, falling back to the JSON file."""
    import json as _j
    stem = os.path.basename(partial_path)
    if stem.endswith('.partial.json'):
        stem = stem[:-len('.partial.json')]
    info = _parse_cache_path(os.path.join(os.path.dirname(partial_path), stem + '.json'))
    pdbid = info.get('pdbid')
    if pdbid:
        try:
            row = _struct_db(pdbid).execute(
                "SELECT analyzed_json FROM partials WHERE cache_key=?", (info['cache_key'],)
            ).fetchone()
            if row:
                return _j.loads(row[0])
        except Exception:
            pass
    return _read_json(partial_path)

def _partial_write(partial_path, data):
    """Write partial analysis state to the per-structure DB."""
    import json as _j, time as _t
    stem = os.path.basename(partial_path)
    if stem.endswith('.partial.json'):
        stem = stem[:-len('.partial.json')]
    info = _parse_cache_path(os.path.join(os.path.dirname(partial_path), stem + '.json'))
    pdbid = info.get('pdbid')
    if not pdbid:
        _write_json(partial_path, data)
        return
    try:
        db = _struct_db(pdbid)
        db.execute("""
            INSERT OR REPLACE INTO partials
            (cache_key, chain, within_type, subgraph_idx, analyzed_json, updated_at, pid)
            VALUES (?, ?, ?, ?, ?, ?, ?)
        """, (
            info['cache_key'],
            info.get('chain') or '',
            info.get('within_type') or '',
            info.get('subgraph_idx'),
            _j.dumps(data, separators=(',', ':'), allow_nan=False),
            _t.time(),
            os.getpid(),
        ))
        db.commit()
    except Exception as e:
        logging.warning('Could not write partial cache for %s: %s', info.get('cache_key', partial_path), e)

def _partial_delete(partial_path):
    """Remove partial analysis state from the DB and any legacy JSON file."""
    stem = os.path.basename(partial_path)
    if stem.endswith('.partial.json'):
        stem = stem[:-len('.partial.json')]
    info = _parse_cache_path(os.path.join(os.path.dirname(partial_path), stem + '.json'))
    pdbid = info.get('pdbid')
    if pdbid:
        try:
            db = _struct_db(pdbid)
            db.execute("DELETE FROM partials WHERE cache_key=?", (info['cache_key'],))
            db.commit()
        except Exception:
            pass
    try:
        os.remove(partial_path)
    except OSError:
        pass

def _knot_cache_path(graph, node_pos_3d, tries, kind='', params=None):
    """Cache file path: <pdbid>/<pdbid>_<chain>_<source>_<within>_<subgraph index>_<nodes>n_<hash>.json.
    The hash covers the graph's edges, node coordinates and the HOMFLY settings, so graphs that
    differ only in e.g. simplification still get distinct files."""
    import hashlib
    params = params or {}
    version = 'v9-contracted-source-classified' if graph.graph.get('strict_homfly') else 'v4-closed'
    h = hashlib.sha256(f'{version}|{tries}|{kind}'.encode())
    for n in sorted(graph.nodes(), key=str):
        c = graph.nodes[n].get('coords')
        if c is None and node_pos_3d is not None:
            c = node_pos_3d.get(n)
        values = None if c is None else [float(x) if graph.graph.get('strict_homfly') else round(float(x), 4) for x in c]
        h.update(f'{n}:{values};'.encode())
    for e in sorted(tuple(sorted((str(u), str(v)))) for u, v in graph.edges()):
        h.update(f'{e};'.encode())
    if graph.graph.get('strict_homfly'):
        source = graph.graph['k5_source_graph']
        for n in sorted(source, key=str):
            h.update(f'{n}:{source.nodes[n]["coords"]};'.encode())
        for root, edges in sorted(graph.graph['k5_branch_trees'].items(), key=lambda item: str(item[0])):
            h.update(f'{root}:{sorted(tuple(sorted(map(str, e))) for e in edges)};'.encode())
        for u, v, path in sorted(graph.graph['k5_source_paths'].values(),
                                 key=lambda item: (str(item[0]), str(item[1]))):
            h.update(f'{u}:{v}:{list(map(str, path))};'.encode())
    within = params.get('within') or kind or 'whole'
    if params.get('simplified'):
        within += '-simplified'
    index = params.get('subgraph_index')
    parts = [params.get('pdbid') or 'unknown', params.get('chain') or 'A', params.get('source') or 'unknown', within,
             '-' if index is None else str(index), f'{graph.number_of_nodes()}n', h.hexdigest()[:12]]
    parts = [re.sub(r'[^A-Za-z0-9.,+-]', '-', str(x)) for x in parts]
    return os.path.join(KNOT_CACHE_DIR, parts[0], '_'.join(parts) + '.json')
def _log(msg):
    """Progress line on the console (long searches otherwise look hung)."""
    import time
    print(f'[{time.strftime("%H:%M:%S")}] {msg}', flush=True)
def _read_json(path):
    import json
    try:
        with open(path) as f:
            return json.load(f)
    except (OSError, ValueError):
        return None
def _write_json(path, data):
    import json
    try:
        os.makedirs(os.path.dirname(path), exist_ok=True)
        tmp = f'{path}.{os.getpid()}.{threading.get_ident()}.tmp'
        with open(tmp, 'w') as f:
            json.dump(data, f, indent=1)
        os.replace(tmp, path)
    except OSError:
        logging.warning('Could not write cache %s', path)
def canonical_cycle(cycle, degree_fn=None):
    """Return a canonical rotation and direction for a cycle node list.

    Rotates so the node with the smallest (degree, str) key is first, then
    orients so str(cycle[1]) <= str(cycle[-1]).  degree_fn should be callable
    as degree_fn(node) → int (e.g. graph.degree); when None, only str is used.
    """
    n = len(cycle)
    if n <= 2:
        return list(cycle)
    if degree_fn is not None:
        start = min(range(n), key=lambda i: (degree_fn(cycle[i]), str(cycle[i])))
    else:
        start = min(range(n), key=lambda i: str(cycle[i]))
    rotated = cycle[start:] + cycle[:start]
    if str(rotated[1]) > str(rotated[-1]):
        rotated = [rotated[0]] + rotated[1:][::-1]
    return rotated


def loop_edges(nodes):
    """Edge set (frozensets) of the cycle through `nodes`, ignoring a repeated closing node."""
    nodes = list(nodes)
    if len(nodes) > 1 and nodes[0] == nodes[-1]:
        nodes = nodes[:-1]
    return {frozenset((nodes[i], nodes[(i + 1) % len(nodes)])) for i in range(len(nodes))}
def find_knotted_loops(graph, node_pos_3d=None, tries=500, workers=None, params=None, max_knotted=None):
    """Cached wrapper around _find_knotted_loops; results are stored in a per-structure SQLite DB
    together with the `params` (PDB ID, source, reduction, numbering, ...) they were computed for, the
    nodes of the analyzed graph and every loop that was analyzed, also those without a knot."""
    path = _knot_cache_path(graph, node_pos_3d, tries, params=params)
    by_str = {str(n): n for n in graph.nodes()}
    data = _cache_read(path)
    if data is not None:
        try:
            loops = data['loops']
            if graph.graph.get('strict_homfly'):
                graph.graph['contraction_disagreements'] = data['contraction_disagreements']
                graph.graph['contraction_disagreement_pairs'] = data['contraction_disagreement_pairs']
            for lp in loops:
                lp['nodes'] = [by_str[n] for n in lp['nodes']]
            return loops
        except (KeyError, TypeError):
            pass
    analyzed = []
    partial_path = path[:-len('.json')] + '.partial.json'
    loops = _find_knotted_loops(graph, node_pos_3d, tries, workers, analyzed=analyzed,
                                partial_path=partial_path, max_knotted=max_knotted)
    disagreements = sum(a.get('source_comparison') == 'different' for a in analyzed)
    if graph.graph.get('strict_homfly'):
        graph.graph['contraction_disagreements'] = disagreements
        graph.graph['contraction_disagreement_pairs'] = sorted({
            (a['source_knot'], a['contracted_knot']) for a in analyzed
            if a.get('source_comparison') == 'different'
        })
    _cache_write(path, dict(
        params=dict(params or {}, tries=tries, nodes=graph.number_of_nodes(),
                    edges=graph.number_of_edges()),
        nodes=[str(n) for n in graph.nodes()],
        contraction_disagreements=disagreements,
        contraction_disagreement_pairs=graph.graph.get('contraction_disagreement_pairs', []),
        loops=[{**lp, 'nodes': [str(n) for n in lp['nodes']]} for lp in loops],
        loops_analyzed=[{**a, 'nodes': [str(n) for n in a['nodes']]} for a in analyzed],
    ))
    _partial_delete(partial_path)
    return loops
def cached_subgraph_homfly(subgraph, node_pos_3d=None, tries=500, params=None):
    """File-cached test_obstruction_knot_homfly; failed/timed-out runs (knot_type None) are not cached."""
    if subgraph.graph.get('strict_homfly'):
        loops = find_knotted_loops(subgraph, node_pos_3d, tries=tries, params=params)
        return (loops[0]['knot'], loops[0]['prob']) if loops else ('0_1', 1.0)
    path = _knot_cache_path(subgraph, node_pos_3d, tries, kind='subgraph', params=params)
    data = _cache_read(path)
    if data is not None:
        try:
            return data['knot_type'], data['prob']
        except (KeyError, TypeError):
            pass
    knot_type, prob = test_obstruction_knot_homfly(subgraph, node_pos_3d, tries=tries)
    if knot_type is not None:
        _cache_write(path, dict(
            params=dict(params or {}, tries=tries, nodes=subgraph.number_of_nodes(),
                        edges=subgraph.number_of_edges()),
            nodes=[str(n) for n in subgraph.nodes()],
            knot_type=knot_type, prob=prob,
        ))
    return knot_type, prob
def _node_coords(graph, n, node_pos_3d):
    c = graph.nodes[n].get('coords')
    if c is None and node_pos_3d is not None:
        c = node_pos_3d.get(n)
    return [float(x) for x in c] if c is not None else (0.0, 0.0, 0.0)
def _homfly_worker(coords, tries):
    """Module-level worker called by ThreadPoolExecutor threads.
    _isolated_homfly releases the GIL during the C/C++ computation (FindLinkHomflyCode +
    LMKNOT), so multiple threads can run HOMFLY calculations in parallel on separate CPUs."""
    return _isolated_homfly(coords, tries)


def _find_knotted_loops(graph, node_pos_3d=None, tries=500, workers=None, analyzed=None, partial_path=None, max_knotted=None):
    """Enumerate loops of `graph` with Topoly and return those that HOMFLY classifies as knotted,
    as dicts with the loop's node sequence, knot type and probabilities (most probable first).
    When max_knotted is set, enumeration stops after that many knotted loops are found."""
    from concurrent.futures import ThreadPoolExecutor, FIRST_COMPLETED, wait as futures_wait
    nodes = list(graph.nodes())
    id_to_node = dict(enumerate(nodes))
    arcs = []
    for u, v in graph.edges():
        arc = []
        for n in (u, v):
            c = graph.nodes[n].get('coords')
            if c is None and node_pos_3d is not None:
                c = node_pos_3d.get(n)
            c = c if c is not None else (0.0, 0.0, 0.0)
            arc.append([nodes.index(n), float(c[0]), float(c[1]), float(c[2])])
        arcs.append(arc)
    if not arcs:
        return []
    import time
    t0 = time.time()
    partial = (_partial_read(partial_path) or {}) if partial_path else {}
    entries = list(partial.get('analyzed', []))

    def loop_key(names):
        return frozenset(frozenset((names[i], names[(i + 1) % len(names)])) for i in range(len(names)))

    done = {loop_key(a['nodes']): a['homfly'] for a in entries}
    if done:
        _log(f'Resuming: {len(done)} loops already analyzed in {os.path.basename(partial_path)}')

    _log(f'Enumerating and analyzing loops of a graph with {len(nodes)} nodes and {len(arcs)} edges '
         f'(pipeline: enumeration and HOMFLY run concurrently on {workers or os.cpu_count()} CPUs; counts logged every 10s)...')

    index = {n: i for i, n in enumerate(nodes)}
    progress = dict(count=0, enum=0, last_save=time.time(), last_log=0.0)
    found = []
    strict = graph.graph.get('strict_homfly')

    def _process_result(ids, names, key, res, cached):
        """Handle one completed HOMFLY result — called from main thread, no lock needed."""
        loop_nodes = [id_to_node[i] for i in ids]
        verdict = classify_homfly(res)
        comparison = {}
        if strict:
            contracted_label = _checked_homfly_label(res, "a cycle of the contracted K_5")
            source = graph.graph['k5_source_graph']
            source_nodes = _original_k5_cycle(graph, loop_nodes)
            source_result = _isolated_homfly([source.nodes[n]['coords'] for n in source_nodes], tries)
            source_label = _checked_homfly_label(source_result, "the corresponding original K_5 cycle")
            verdict = classify_homfly(source_result)
            comparison = dict(source_knot=source_label, contracted_knot=contracted_label,
                              source_homfly=source_result,
                              source_comparison=_compare_knot_labels(contracted_label, source_label))
        if analyzed is not None:
            analyzed.append(dict(nodes=loop_nodes, homfly=res, knotted=verdict is not None, **comparison))
        if not cached:
            done[key] = res
            entries.append(dict(nodes=names, homfly=res))
        progress['count'] += 1
        now = time.time()
        if now - progress['last_log'] > 10:
            progress['last_log'] = now
            _log(f'HOMFLY: {progress["count"]}/{progress["enum"]} analyzed '
                 f'({len(found)} knotted, {now - t0:.0f}s elapsed)')
        if partial_path and now - progress['last_save'] > 30:
            progress['last_save'] = now
            _partial_write(partial_path, dict(analyzed=entries))
        if verdict is None:
            return None
        return dict(nodes=loop_nodes, knot=verdict[0], prob=verdict[1], unknot_prob=verdict[2], **comparison)

    n_workers = workers or max(1, (os.cpu_count() or 2) - 2)
    max_pending = n_workers * 4

    cycle_iter = (
        ([index[n] for n in c], [list(_node_coords(graph, n, node_pos_3d)) for n in c])
        for c in (canonical_cycle(raw, graph.degree)
                  for raw in nx.simple_cycles(nx.Graph(graph.edges()))
                  if len(raw) >= 3)
    )
    # pending maps future -> (ids, names, key)
    pending = {}
    cycles_done = False
    stop_flag = False

    with ThreadPoolExecutor(max_workers=n_workers) as pool:
        while True:
            while len(pending) < max_pending and not cycles_done and not stop_flag:
                try:
                    ids, coords = next(cycle_iter)
                    names = [str(id_to_node[i]) for i in ids]
                    key = loop_key(names)
                    progress['enum'] += 1
                    now = time.time()
                    if now - progress['last_log'] > 10:
                        progress['last_log'] = now
                        _log(f'  {progress["enum"]} loops enumerated so far ({now - t0:.0f}s)')
                    if key in done:
                        # Cached: process immediately in main thread, no process overhead
                        r = _process_result(ids, names, key, done[key], cached=True)
                        if r is not None:
                            found.append(r)
                            if max_knotted is not None and len(found) >= max_knotted:
                                stop_flag = True
                        continue
                    fut = pool.submit(_homfly_worker, coords, tries)
                    pending[fut] = (ids, names, key)
                except StopIteration:
                    cycles_done = True
                    _log(f'Enumerated {progress["enum"]} loops in {time.time() - t0:.0f}s')
            if not pending:
                break
            done_set, _ = futures_wait(pending.keys(), return_when=FIRST_COMPLETED)
            for f in done_set:
                ids, names, key = pending.pop(f)
                try:
                    res = f.result()
                except Exception:
                    res = None
                r = _process_result(ids, names, key, res, cached=False)
                if r is not None:
                    found.append(r)
                    if max_knotted is not None and len(found) >= max_knotted:
                        stop_flag = True
                        _log(f'Early exit: {len(found)}/{max_knotted} knotted loops found')

    if partial_path:
        _write_json(partial_path, dict(analyzed=entries))
    _log(f'Loop analysis finished: {len(found)} knotted of {progress["count"]} analyzed '
         f'({progress["enum"]} enumerated, {time.time() - t0:.0f}s)')
    return sorted(found, key=lambda r: -r['prob'])
def test_obstruction_knot_homfly(subgraph, node_pos_3d=None, tries=500):
    """Test if the obstruction subgraph forms a knot using Topoly's HOMFLY algorithm with `tries` tries.
    Returns (knot_type, probability)."""
    if subgraph is None or subgraph.number_of_nodes() == 0 or subgraph.number_of_edges() == 0:
        return None, 0.0

    node_coords = {}
    for n in subgraph.nodes():
        coord = subgraph.nodes[n].get('coords')
        if coord is None and node_pos_3d and n in node_pos_3d:
            coord = node_pos_3d[n]
        if coord is not None:
            node_coords[n] = [float(coord[0]), float(coord[1]), float(coord[2])]

    branch_nodes = [n for n in subgraph.nodes() if subgraph.degree(n) != 2]
    if not branch_nodes and subgraph.number_of_nodes() > 0:
        branch_nodes = [next(iter(subgraph.nodes()))]

    visited = set()
    arcs = []
    for u in branch_nodes:
        for v in subgraph.neighbors(u):
            e = frozenset((u, v))
            if e in visited:
                continue
            visited.add(e)
            path = [u, v]
            curr, prev = v, u
            while subgraph.degree(curr) == 2 and curr not in branch_nodes:
                nbrs = [n for n in subgraph.neighbors(curr) if n != prev]
                if not nbrs:
                    break
                nxt = nbrs[0]
                visited.add(frozenset((curr, nxt)))
                path.append(nxt)
                prev, curr = curr, nxt
            arcs.append(path)

    for u, v in subgraph.edges():
        e = frozenset((u, v))
        if e not in visited:
            visited.add(e)
            path = [u, v]
            curr, prev = v, u
            while curr != u:
                nbrs = [n for n in subgraph.neighbors(curr) if n != prev]
                if not nbrs:
                    break
                nxt = nbrs[0]
                visited.add(frozenset((curr, nxt)))
                path.append(nxt)
                prev, curr = curr, nxt
            arcs.append(path)

    node_to_id = {n: i for i, n in enumerate(subgraph.nodes())}
    arcs_4d = []
    for p in arcs:
        arc_pts = []
        for n in p:
            coord = node_coords.get(n, [0.0, 0.0, 0.0])
            arc_pts.append([node_to_id[n], float(coord[0]), float(coord[1]), float(coord[2])])
        arcs_4d.append(arc_pts)

    node_coords_list = [node_coords[n] for n in subgraph.nodes() if n in node_coords]

    try:
        return _evaluate_subgraph_knot_worker(arcs_4d, node_coords_list, tries)
    except Exception as e:
        log.warning(f"HOMFLY worker failed: {e}")
        return None, 0.0
