"""Theta curve identification with the UIUC-ESDL Yamada library.

https://github.com/UIUC-ESDL/Yamada (``pip install git+https://github.com/UIUC-ESDL/Yamada``)

The library projects the curve, builds its diagram and computes the Yamada polynomial; it has no
table of named curves, so the polynomial is looked up in ``yamada_types.Yamada``. Neither topoly
nor knotpy is used here, which makes the result an independent check of those two backends.

Two properties of the library matter:

* Its skein recursion visits about 3^crossings diagrams. The polygon is therefore reduced first (KMT
  moves in 3D, then Reidemeister moves on the diagram) and diagrams that still have more
  than ``MAX_CROSSINGS`` crossings are not evaluated.
* Its ``normalize_poly`` identifies a curve with its mirror image. Here only the factor +-A^k, which
  depends on the diagram, is removed, so the handedness is kept.
"""
import threading
import warnings

import numpy as np

MAX_CROSSINGS = 9
MAX_PROJECTIONS = 25
R3_TRIES = 20
TOO_MANY_CROSSINGS = 'TMC'

# PARI, used by the library for polynomial arithmetic, is not thread-safe.
_LOCK = threading.RLock()
_LIBRARY = None


def _library():
    """Import the library on first use, without letting it change the matplotlib backend."""
    global _LIBRARY
    if _LIBRARY is None:
        import matplotlib
        use = matplotlib.use
        # The library calls matplotlib.use('TkAgg') on import, which fails on headless servers.
        matplotlib.use = lambda *args, **kwargs: None
        try:
            import yamada
            from yamada.sgd.reidemeister import reidemeister_simplify
        except ImportError as e:
            raise ImportError("The UIUC-ESDL Yamada library is not available") from e
        finally:
            matplotlib.use = use
        warnings.filterwarnings('ignore', message='The hashes produced for graphs without node or edge',
                                category=UserWarning)
        _LIBRARY = yamada.SpatialGraph, reidemeister_simplify
    return _LIBRARY


def _removable(a, b, c, starts, ends, eps):
    """True if no segment other than ab and bc meets the triangle abc, so that b can be removed.

    Segments may touch the triangle only by ending in a or c. Coplanar segments are treated as
    obstacles unless they are clearly away from the triangle, which only makes the reduction weaker.
    """
    if min(np.linalg.norm(b - a), np.linalg.norm(c - b)) < eps:
        return True  # repeated point
    normal = np.cross(b - a, c - a)
    area = np.linalg.norm(normal)
    if area < eps:
        return float((b - a) @ (c - b)) > 0  # b lies on the segment ac
    normal /= area
    p = (starts - a) @ normal
    q = (ends - a) @ normal
    crossing = (np.minimum(p, q) < eps) & (np.maximum(p, q) > -eps)
    for s, e, ds, de in zip(starts[crossing], ends[crossing], p[crossing], q[crossing]):
        if abs(ds) < eps and abs(de) < eps:
            # Coplanar: separated if one side of the triangle has the whole segment beyond it.
            for u, v in ((a, b), (b, c), (c, a)):
                inward = np.cross(normal, v - u)
                inward /= np.linalg.norm(inward)
                if max((s - u) @ inward, (e - u) @ inward) < -eps:
                    break
            else:
                return False
            continue
        shared = min(np.linalg.norm(x - y) for x in (s, e) for y in (a, c)) < eps
        if shared:
            continue  # not coplanar, so it meets the plane only in the common endpoint
        point = s + (e - s) * np.clip(ds / (ds - de), 0, 1)
        for u, v in ((a, b), (b, c), (c, a)):
            inward = np.cross(normal, v - u)
            if (point - u) @ inward / np.linalg.norm(inward) < -eps:
                break
        else:
            return False
    return True


def reduce_arcs(arcs):
    """Remove bends of the arcs (lists of 3D points) without passing one strand through another."""
    arcs = [[np.asarray(p, float) for p in arc] for arc in arcs]
    points = np.array([p for arc in arcs for p in arc])
    eps = 1e-7 * max(float(np.ptp(points, axis=0).max()), 1e-30)
    changed = True
    while changed:
        changed = False
        for k, arc in enumerate(arcs):
            i = 1
            while i < len(arc) - 1:
                others = [seg for j, other in enumerate(arcs) for n, seg in enumerate(zip(other, other[1:]))
                          if j != k or n not in (i - 1, i)]
                starts = np.array([s for s, _ in others])
                ends = np.array([e for _, e in others])
                if _removable(arc[i - 1], arc[i], arc[i + 1], starts, ends, eps):
                    del arc[i]
                    changed = True
                else:
                    i += 1
    return arcs


def _diagram(arcs):
    """Diagram of the theta curve given by three arcs with common first and last points."""
    SpatialGraph, reidemeister_simplify = _library()
    pos, edges = {'u': tuple(arcs[0][0]), 'w': tuple(arcs[0][-1])}, []
    for k, arc in enumerate(arcs):
        names = ['u'] + [f'a{k}n{i}' for i in range(1, len(arc) - 1)] + ['w']
        pos.update(zip(names[1:-1], map(tuple, arc[1:-1])))
        edges.extend(zip(names, names[1:]))
    graph = SpatialGraph(nodes=list(pos), pos=pos, edges=edges, max_iter=MAX_PROJECTIONS)
    diagram = graph.to_spatial_graph_diagram()
    diagram.simplify_diagram()
    return reidemeister_simplify(diagram, R3_TRIES)[0]


def coefficients(polynomial):
    """Integer coefficients by increasing power of A, which removes the factor A^k."""
    values = [int(c) for c in polynomial.numerator().Vec()][::-1]
    while values and values[0] == 0:
        values.pop(0)
    return values


def table_label(values):
    """Name of the curve with these coefficients (up to sign) in the table, or None."""
    from yamada_types import Yamada
    for sign in (1, -1):
        label = Yamada.get(' '.join(str(sign * c) for c in values))
        if label is not None:
            return label
    return None


def identify(arcs):
    """Return (table label or None, polynomial or None) of a theta curve.

    `arcs` are the three arcs as lists of 3D points, all from the same branch point to the other.
    The label is ``TOO_MANY_CROSSINGS`` (without polynomial) if the diagram is too large to evaluate.
    """
    with _LOCK:
        diagram = _diagram(reduce_arcs(arcs))
        if len(diagram.crossings) > MAX_CROSSINGS:
            return TOO_MANY_CROSSINGS, None
        values = coefficients(diagram.yamada_polynomial(normalize=False))
        from cypari import pari
        return table_label(values), str(pari(values).Polrev('A'))
