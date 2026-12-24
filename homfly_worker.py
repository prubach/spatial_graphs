"""Standalone HOMFLY worker process.

Topoly's HOMFLY C code can segfault or allocate without bound on some loops, and is not thread-safe.
Running it in separate processes keeps a crash from corrupting (or killing) the Dash server.

Modes:
  python homfly_worker.py            read one pickled (chain, tries) from stdin, write the pickled result
  python homfly_worker.py --serve    answer pickled (chain, tries) requests from stdin until EOF

Set HOMFLY_WORKER_MAX_BYTES to cap the worker's address space (a loop that needs more fails cleanly).
"""
import os
import pickle
import sys


def compute(chain, tries=None):
    """HOMFLY of a closed chain as {knot: probability}, or None if it failed."""
    _tries = tries or 500
    try:
        # Fast path: GIL-free C/C++ pipeline (FindLinkHomflyCode + LMKNOT), only in newer topoly builds.
        from topoly.topoly_homfly_full import homfly_coords
        emcode, poly = homfly_coords(chain, _tries)
        if poly is None:
            raise RuntimeError("homfly_coords returned None")
        # Empty emcode = unknot (no crossings)
        if not emcode or poly == '[[1]]':
            return {'0_1': 1.0}
        # Convert raw LMKNOT polynomial to knot name via topoly's dictionary
        from topoly.invariants import translate_polvalues
        from topoly.params import Translate
        poly_key = poly.replace('\n', '|')
        knot_name = translate_polvalues(
            poly_key, 'Homfly', translate=Translate.YES,
            chiral=True, minimal=True, external_dictionary='')
        return {knot_name: 1.0} if knot_name else {poly_key: 1.0}
    except ImportError:
        pass
    except MemoryError:
        return None
    except Exception:
        pass
    try:
        import topoly as tp
        res = tp.homfly(chain, closure=tp.Closure.CLOSED, run_parallel=False, chiral=True, hide_trivial=False)
        # A closed chain yields a single knot name instead of a probability dict.
        if isinstance(res, str):
            return {res: 1.0} if res else None
        return res or None
    except Exception:
        return None


def _limit_memory():
    limit = int(os.environ.get('HOMFLY_WORKER_MAX_BYTES') or 0)
    if limit > 0:
        import resource
        resource.setrlimit(resource.RLIMIT_AS, (limit, limit))


def main():
    # Results go to a private copy of stdout; stray prints from topoly's C code (write(1, ...)) go to stderr.
    out = os.fdopen(os.dup(1), 'wb')
    os.dup2(sys.stderr.fileno(), 1)
    sys.stdout = sys.stderr
    inp = sys.stdin.buffer
    _limit_memory()
    import topoly  # noqa: F401  (load before the first request so requests are fast)
    if '--serve' in sys.argv[1:]:
        out.write(b'R')  # ready
        out.flush()
        while True:
            try:
                chain, tries = pickle.load(inp)
            except EOFError:
                return
            pickle.dump(compute(chain, tries), out)
            out.flush()
    chain, tries = pickle.load(inp)
    pickle.dump(compute(chain, tries), out)
    out.flush()


if __name__ == '__main__':
    main()
