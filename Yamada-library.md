The Yamada library's `normalize_poly` merges a curve with its mirror image, so I can't use it for chirality. I'll check which reference tables are available, and why two tests already fail.

Now the PDF version bump, a clearer message for oversized diagrams, tests and docs.

reportlab isn't in either venv, so I'll install a throwaway copy in the scratchpad only.

The 1A8E PDF was written. I need to know whether 4DOU is slow because of my code or because of the existing loop search.

The report is right. 4DOU is still in the existing whole-graph loop search and hasn't reached my code, so I'll stop it and go straight to the theta search.

Topoly and the new backend agree on all 174 knotted thetas from the three proteins. Last, a full test run, and a check that nothing leaked into your real cache.

My earlier failed `ln` left a stray `reportlab` symlink in the repo, so I'll remove that. Test discovery also found nothing (`tests` isn't a package), so I'll name the modules explicitly.

The UIUC Yamada library now works as a third way to identify theta curves, called `yamada`, alongside `topoly` and `knotpy`. It gave the same type and chirality as topoly on all 174 knotted thetas I compared in 1A8E, 4DOU and 1AOC. Nothing is committed yet.

## How it works
The new code is in `theta_yamada.py`. The library computes the polynomial but has no table of named curves, so I look the result up in your existing `yamada_types.py`. The calculation uses neither topoly nor knotpy, so it is an independent check.

I had to work around two things in the library:
- **Speed:** run time grows about 3× per crossing, and one unsimplified random curve ran for over 5 minutes. I now simplify the curve first, which brings the protein thetas to about 0.05 s each. Anything still above 9 crossings is reported as too complex (`TMC`) instead of hanging.
- **Chirality:** its own normalization treats a curve and its mirror image as the same, so I replaced that step to keep `+` and `-` apart.

## Where you'll see it
- **App:** there is a new "Yamada (UIUC)" option next to topoly and knotpy.
- **Theta search:** it is tried when topoly and knotpy give no name. `precompute_cache.py` also runs it on every reported curve, including already cached ones, so expect roughly 10 extra minutes for 10,000 thetas.
- **Reports:** it has its own column in the PDF and its own field in the JSON.

## Checks
- **knotpy's table:** all 10 of its tabulated curves are identified correctly.
- **Random curves:** it matched topoly on 124 of 125. Topoly returned `Unknown` for the other one; this method says `T0_1`, and topoly agrees once the curve is simplified.
- **Composites:** it names `T0_1#+3_1`, which knotpy can't.
- **Tests:** the 8 new tests pass. Four older tests fail with or without my changes; at least the two theta ones appear to share cached results between tests.

## Things to know
- **Missing packages:** `knotpy` and `reportlab` aren't installed in your `sage` environment, so the knotpy option and PDF reports fail there. I tested them with temporary copies outside the environment.
- **Naming:** some mirror pairs follow topoly's names, so `T4_1.1` here is `+T4_1` in knotpy.
- **Existing quirk:** clicking "Classify" with knotpy saves its result in the report's Topoly column. I avoided this for the new method but left knotpy as it was.


python -m pip wheel /pol/dev/ilbsm/Yamada/