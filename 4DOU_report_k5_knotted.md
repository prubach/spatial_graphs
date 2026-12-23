
Let me first check the SQLite cache structure for 4DOU's k5knot results and look for how "distinctness" is defined in the code:

Now I have the complete picture. Here's the analysis result:

---

**All 461,905 are genuinely distinct** — the deduplication at line 794 of `graph_algorithms.py` uses `frozenset(frozenset(e) for e in model.edges())` which correctly identifies unique subgraphs by their edge sets. There are no duplicates in the returned list.

**But there is a serious problem with the count itself**: 94.6% of the 1,012 knotted loops hit the hard `limit=1000` cap in `enumerate_k5_minors`. The function signature is `enumerate_k5_minors(graph, must_contain=None, limit=1000, ...)` and `_iter_k5_minors` stops at that cap. So for each of those 957 loops, only 1,000 of an unknown (likely much larger) number of K_5 minors were enumerated.

The raw numbers:
| Stat | Value |
|------|-------|
| Loops processed | 1,012 |
| Loops hitting the 1,000-model cap | 957 (94.6%) |
| Total model instances across loops | 983,355 |
| Cross-loop duplicates (same edge set, different loop) | 521,450 (53%) |
| **Distinct by edge set (what the app shows)** | **461,905** ✓ |

So 461,905 distinct subgraphs is a real number, but it's an undercount — the true number of distinct K_5 minors containing a knotted loop is likely far higher. The 1,000-per-loop cap is by design (to keep enumeration tractable), and the 53% cross-loop overlap rate shows the deduplication is doing real work.

If you want to reduce the displayed count to something more meaningful (models that are topologically interesting rather than minor variations), the main lever would be to deduplicate further — e.g., by knot type of their contained loops, or by isomorphism rather than just edge identity. But by the current definition (distinct edge set), the count is correct.