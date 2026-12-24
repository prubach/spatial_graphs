Every theta view runs simplification plus HOMFLY, and the job loops over 1000 thetas × 2 views. To find what grows, I'll measure memory per step locally on 4DOU.

Local machine has only ~9 GB free, so I'll run the measurement under an 8 GB memory cap with a small number of thetas.

The views stay flat when run on their own, so the growth must come from the running app itself (state, caches, request threads). Reading the rest of the polling path:

Found something important: the wheel's `topoly_homfly` links against an external `libhomfly.so` and `libgc.so.1` (the Boehm garbage collector). Checking which symbols it uses from them:

The app is up locally on 4DOU. Next I'll click "Knotted theta curves" and log the process's memory every 20 s while it runs.

The theta search phase is flat (~565 MB). Waiting for it to finish and for the 2000-view phase to start:

The extension modules don't call these themselves; they link to external shared libraries. Checking those:

`LMKNOT` itself never opens or closes files; only lmpoly's unused `main()` does. The other library with file calls is `libknotfinder.so`. Finding its source:

`ptrace_scope` blocks attaching to a running process, but I can start the app under `strace` instead. The theta results are cached now, so the view job starts right after the click.

That failure notice is just the old app instance I stopped. Restarting it under `strace`:

The app crashed with a segfault while tracing. Looking at the trace around the bad closes and right before the crash:

Now replacing the in-process `_isolated_homfly` with a pool of these workers, and resetting cppyy's signal handlers after the OGDF import:

Checking that `cppyy` is exported by the star import, that the handlers are reset, and that the pool works, including recovery from a killed worker:

The background job has finished all 2000 views (1000 thetas are shown, the same as on your server). Final numbers, then I'll stop the local app:

That failure notice is from me stopping the app. Last check: the test suite, compared with the 9 failures that were there before:

On 4DOU, memory now stays around 1.6 GB in total, well under your 48 GB. The 56 GB growth wasn't a leak in the theta view job. It came from a chain of failures, and the same chain caused the `Bad file descriptor` errors and the `malloc(): corrupted top size` crash from your first report:

1. **topoly's HOMFLY sometimes segfaults on a loop.** In my run it happened 6 times over the 2000 views.
2. **cppyy then prevents a clean crash.** `ogdf_python` loads cppyy, which installs its own handler for segfaults and aborts. When HOMFLY crashed, that handler printed `*** Break ***`, ran a backtrace script, closed file descriptors in the live process, and then let it keep running.
3. **The app kept running on a corrupted heap.** Those closed descriptors were other threads' sockets and files, hence `Bad file descriptor`. Memory grew from there until malloc aborted.

I reproduced this locally: 4DOU, your server's topoly wheel, run under `strace`. The trace shows the segfault in a HOMFLY thread, followed by cppyy's handler closing descriptors in the main process.

**What I changed:**
- **HOMFLY now runs in separate worker processes** (`homfly_worker.py --serve`, managed from `graph_algorithms.py`). A segfault only kills that worker; the loop is logged as inconclusive and a new worker starts. This replaces the lock I added for your first report, since separate processes can't share topoly's unsafe state.
- **Each worker has a hard memory cap** of 3 GB by default. A loop that needs more fails cleanly instead of growing the server.
- **The number of workers fits a 42 GB budget**, which leaves room for the app itself under 48 GB. On your server that means 14 workers (16 CPUs − 2). Workers are restarted every 2000 loops, which hands back memory leaked inside topoly.
- **cppyy's crash handlers are removed** right after OGDF is imported, so a crash anywhere else in the process ends it cleanly instead of corrupting it.

You can tune the limits with environment variables: `HOMFLY_WORKER_MAX_GB`, `HOMFLY_MEMORY_BUDGET_GB`, and `HOMFLY_WORKERS`.

**Result on the same 4DOU run, after the fix:**

| | Before | After |
|---|---|---|
| `Bad file descriptor` errors | appear as soon as the job starts | 0 |
| Memory | grows (56 GB on your server) | flat: about 0.7 GB app + 0.9 GB for 6 local workers |
| HOMFLY segfaults | corrupt the server | 6, each confined to its worker |
| Background job | crashes | all 2000 views finished |

`tests/test_theta_classification.py` has the same 9 failures it had before my changes.

**Before you deploy:**
- Deploy `homfly_worker.py` together with `graph_algorithms.py`; the workers run it with the same Python as the app.
- Each of the 6 segfaulting loops now shows up as an inconclusive result. Installing a topoly build that doesn't crash (the `yamada_cpp` build from your first report) would give them real answers.
- The theta classification (topoly Yamada) still runs inside the app process. If it segfaults, the app now exits cleanly instead of carrying on corrupted, and the checkpointing from the previous fix lets the search resume after a restart.

Nothing is committed yet.
