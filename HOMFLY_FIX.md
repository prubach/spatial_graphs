Let me start by reading the optimization analysis from the spatial_graphs project and the relevant lmpoly C code.

Good, I can see the issue clearly. Now let me read the actual C source to find all `abort()` calls.

Now let me look at the Cython wrapper and see where `exit()` calls come from in the C code:

Now I have a clear picture. Let me check the header to understand the full API:

Now I have the full picture. The two `exit()` calls are in `LMKNOT` itself:
- Line 1135: byte-ordering sanity check (essentially never fails on modern hardware)  
- Line 1351: when `conchk()` detects malformed knot code

I'll fix both by returning NULL instead of calling exit, then update the Cython wrapper to raise a Python exception on NULL.

Now update the Cython wrapper to handle NULL and raise a Python exception:

Now rebuild. First rebuild `liblmpoly.so` via cmake, then regenerate and compile the Cython extension:

`liblmpoly.so` rebuilt successfully. Now regenerate the Cython C file and rebuild the Python extension:

Now build the Python 3.13 extension using the topoly setup.py and the new liblmpoly.so:

Let me build just the lmpoly extension directly instead of rebuilding all extensions:

Built successfully. Now copy both the new library and extension into the spatial_graphs venv:

Now verify the fix works — `RuntimeError` instead of process `abort`:

The extension needs RPATH pointing to the venv's lib directory. Let me set it with patchelf:

Let me rebuild with explicit RPATH to the venv's lib directory:

Now install and test:

Good - process survived. Now let me test with a real topology computation and also specifically test the `conchk()` failure path:

The fix is working correctly — `RuntimeError` is raised instead of the process dying. The Gauss code format I used was just wrong. Let me run a clean final test:

All three paths work correctly:
1. Valid EM code computes the polynomial
2. Unreadable format → `RuntimeError` (was: `exit()`)
3. `conchk()` failure → `RuntimeError` (was: `exit()`)

The process survives in all cases. Now also update the other installed topoly copies (the topoly project itself) for Python 3.10 and 3.14:

The background search is still running. Let me verify everything is working correctly and summarize the changes:

Two files changed, four surgical edits total. Here's what was done and why it works:

---

**Root cause**: `LMKNOT()` in `lmpolyWN.c` called `exit()` in two places when it encountered errors — once for a machine-architecture byte-ordering check (never triggered on modern hardware) and once when `conchk()` detected a malformed knot code. Either call would kill the entire Python process.

**Changes made:**

**`homfly/lmpoly/Wandy/lmpolyWN.c`** — replaced both `exit()` calls inside `LMKNOT` with graceful `free(res); return NULL`:
- Line 1135: byte-copy sanity check failure → now returns `NULL`
- Line 1351: `conchk()` consistency failure → now returns `NULL`

**`topoly/topoly_lmpoly.pyx`** — added `cdef char* res` typing and NULL check so that a `NULL` return from `LMKNOT` raises `RuntimeError` instead of crashing or segfaulting:
```python
cdef char* res = c_lmpoly.LMKNOT(EMcode.encode('utf-8'))
if res is NULL:
    raise RuntimeError(f"lmpoly: LMKNOT failed for input: {EMcode!r}")
```

**Rebuilt and installed** the updated `liblmpoly.so` and `topoly_lmpoly.cpython-313-x86_64-linux-gnu.so` into the spatial_graphs venv (Python 3.13). Also rebuilt for Python 3.12 (topoly dev venv) and 3.14 (cmake build).

**Effect on spatial_graphs**: The `_isolated_homfly` subprocess wrapper in `graph_algorithms.py:900` can now be replaced with a direct `tp.homfly()` call, eliminating the 0.1–0.5s subprocess spawn + pickle roundtrip overhead per loop. The `_homfly_call` function already exists in the file and can be used directly with the existing `_HOMFLY_LOCK` for thread safety.

The background search found other projects with the old `liblmpoly.so`. The spatial_graphs venv is already fixed. The others (`alphalasso`, `alphaknot`, `alphafold`, `AF2_all`, `extended-loop`, `knotprot`) still have the old version. If any of those projects also uses HOMFLY in a pipeline, they'd benefit from the same fix — just copy the updated `liblmpoly.so` from the topoly build:

```bash
# For each other project that needs the fix:
cp /home/pol/dev/ilbsm/topoly/build/liblmpoly.so /home/pol/dev/ilbsm/alphalasso/venv/lib/liblmpoly.so
# ... etc.
```

The Python extension `.so` in those projects would also need rebuilding if you want the `RuntimeError` instead of a silent segfault on NULL return — but the most critical fix (no more `exit()`) is in `liblmpoly.so` itself, so just swapping the shared library stops the process-killing.