## How the knotted theta curve search works

A **theta graph** is a graph with exactly two degree-3 nodes ("branch nodes") joined by three internally-disjoint paths (arcs). The search builds candidate theta subdivisions using a **cycle-plus-path** strategy:

1. For every simple cycle in the protein graph, it identifies which cycle nodes have degree ≥ 3 (branch candidates).
2. For each pair of branch nodes `(u, v)` on that cycle, it enumerates all simple paths from `u` to `v` using only nodes *not* inside the cycle (so the path is internally disjoint from the cycle).
3. Each (cycle, path) pair defines a theta subdivision. It is validated with `is_theta_graph`, then classified.

To avoid exploring trivial cases first, cached knotted loops from the HOMFLY cache are used as **seeds** — the search starts from cycles already known to be knotted, which are likely to form knotted thetas quickly.

**A theta is added to results** if either:
- Its Yamada polynomial identifies it as a nontrivial curve (`name ≠ 'T0_1'`), or
- One of its three constituent cycles has a nontrivial HOMFLY knot label (`knot ≠ '0_1'`), stored as `knotted_constituent`.

The search is bounded by result count (1000), candidate count (20 000), cycle count (20 000), and wall time (30 min). These are checked between operations, so a single Yamada computation can exceed the deadline.

## Why "unlisted or inconclusive Yamada classification" appears

Yamada classification is computed by `topoly.yamada()` and the result is normalized against the known theta table. It fails to produce a named type (`name = None`) in three situations:

1. **topoly raises an exception** (coordinates out of range, PD code failure, internal timeout) — stored as `theta_classification_error`.
2. **topoly returns a label that doesn't match the naming pattern** `T<n>_<m>` — `_normalize_name()` returns `(None, None)`.
3. **The Yamada polynomial isn't in the knotpy lookup table** (only covers up to 5 crossings) — the polynomial is computed but doesn't match any entry.

When topoly and knotpy give no name (without an exception), the UIUC-ESDL Yamada library (`theta_yamada.py`) is tried as well; a nontrivial name from it counts as evidence of knotting.

In all three cases the theta is still included in results *if* a knotted constituent cycle was found as backup evidence. The warning counter `unknown` tracks how many candidates fell into this state.

---

## Adding the Yamada type to the navigation info

Now I'll add it to `update_info` in `dash_graphs.py`:

The info line now shows, for example:

- **`Knotted theta curve 2 of 10 — Yamada +T3_1`** — classified, chiral
- **`Knotted theta curve 3 of 10 — Yamada T4_1`** — classified, achiral (no chirality prefix)
- **`Knotted theta curve 5 of 10 — unlisted Yamada, constituent 3_1`** — Yamada failed to match the table but a knotted constituent was found as backup evidence
- **`Knotted theta curve 7 of 10 — Yamada +T3_1, constituent 3_1`** — both kinds of evidence present simultaneously
- **`Knotted theta curve 9 of 10 — Yamada classification error, constituent 4_1`** — topoly threw an exception but constituent proves knotting

The chirality prefix (`+`/`-`) matches the knotpy table convention: `+` means the curve as listed, `-` its mirror image. Achiral curves and cases where chirality is unknown show no prefix.