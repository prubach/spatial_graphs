Here's the analysis:

---

## Precompute cost breakdown

### #1 — HOMFLY subprocess spawning (dominant cost everywhere)

Every knot classification call in `_isolated_homfly` (`graph_algorithms.py:900`) spawns a **fresh Python subprocess** via `subprocess.run([sys.executable, 'homfly_worker.py'])`. This is necessary because `liblmpoly.so` can call `abort()` which would crash the parent. The C++ HOMFLY computation itself is fast; the subprocess startup and pickle roundtrip adds ~0.1–0.5s overhead **per loop**. For 4DOU with thousands of loops in the knotted-loop analysis pass, this is the main wall-clock cost.

**Topoly relevance:** If `liblmpoly` can be fixed to raise a Python exception instead of calling `abort()`, the subprocess wrapper disappears entirely and HOMFLY calls drop to milliseconds with no process spawn overhead.

### #2 — Loop enumeration (`nx.simple_cycles`, `graph_algorithms.py:1234`)

The cycle enumeration is exponential in the cyclomatic number. 4DOU (55 nodes, 71 edges) has cyclomatic number 17 → up to 2¹⁷ ≈ 130k cycles enumerated in pure Python before HOMFLY is called on any of them. The comment explicitly notes that topoly's own `find_loops` is *worse* on large graphs, so the current code already avoids it here. This is a Python bottleneck, not topoly.

### #3 — K5 minor enumeration (`_iter_k5_minors`, `graph_algorithms.py:602`)

Pure Python combination search — for k5knot on 4DOU the logs showed 350k–1.4M edge-removal combinations per block, each iteration checking planarity. No topoly involvement. Parallelising or rewriting this in C would give a large speedup.

### #4 — KMT reduction per subgraph (`simplify_subgraph_topoly`, `graph_algorithms.py:770`)

Calls `tp_g.reduce(method=KMT)` → `libpreprocess.so` (C++). Runs twice per obstruction (original + simplified). The C++ is fast but it's called many times; for 4DOU with ~12 K5 minors already found within the timeout, this is a few minutes total. Not the primary bottleneck.

### #5 — Theta Yamada + HOMFLY (`theta_classification.py:534`)

Calls `tp.yamada()` per theta candidate and `_isolated_homfly` per constituent cycle. With 10,000 candidates in 4DOU it compounds, but each individual call is fast — cost is entirely volume, not per-call latency.

---

## Where to focus

| Priority | Bottleneck | Fix |
|---|---|---|
| 1 | subprocess per HOMFLY call | Fix `liblmpoly` to raise instead of `abort()` |
| 2 | Loop explosion before HOMFLY | Early-exit once enough knotted loops found; or parallelize enumeration |
| 3 | K5 combination search | Rewrite `_iter_k5_minors` in C or Cython |
| 4 | Batching | Even without fixing abort(), batching N loops per subprocess reduces spawn overhead N× |

The highest-leverage change by far is in topoly: eliminating the subprocess per HOMFLY call. Everything else is secondary.