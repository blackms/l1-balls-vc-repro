# ctypes wrappers for spheres.c + an independent pure-Python (fractions) verifier.
import ctypes, os, itertools
from fractions import Fraction as F
import numpy as np
_here = os.path.dirname(os.path.abspath(__file__))
_so = os.environ.get("SPHERES_LIB") or os.path.join(_here, os.pardir, "build", "libspheres.so")
if not os.path.exists(_so): raise SystemExit("libspheres.so not found: run `make build` in the package directory (or set SPHERES_LIB)")
_lib = ctypes.CDLL(_so)
_lib.exact_count.restype = ctypes.c_longlong
_lib.exact_count.argtypes = [ctypes.c_int, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_longlong, ctypes.c_void_p]
_lib.fast_count.restype = ctypes.c_longlong
_lib.fast_count.argtypes = [ctypes.c_int, ctypes.c_void_p]

def fast_count(P):
    P = np.ascontiguousarray(P, dtype=np.int64); d = P.shape[1]; assert P.shape[0] == d + 1
    return int(_lib.fast_count(d, P.ctypes.data))

def exact_count(P, want_boxes=False, maxout=200000):
    P = np.ascontiguousarray(P, dtype=np.int64); d = P.shape[1]; assert P.shape[0] == d + 1
    ns = ctypes.c_longlong(0)
    if want_boxes:
        out = np.zeros((maxout, d), dtype=np.int32)
        c = int(_lib.exact_count(d, P.ctypes.data, out.ctypes.data, maxout, ctypes.byref(ns)))
        return c, out[:min(c, maxout)].copy(), int(ns.value)
    c = int(_lib.exact_count(d, P.ctypes.data, None, 0, ctypes.byref(ns)))
    return c, int(ns.value)

def solve_frac(A, b):
    n = len(A); M = [[F(x) for x in row] + [F(bb)] for row, bb in zip(A, b)]
    for k in range(n):
        p = next((i for i in range(k, n) if M[i][k] != 0), None)
        if p is None: return None
        M[k], M[p] = M[p], M[k]
        inv = 1 / M[k][k]; M[k] = [x * inv for x in M[k]]
        for i in range(n):
            if i != k and M[i][k] != 0:
                f = M[i][k]; M[i] = [x - f * y for x, y in zip(M[i], M[k])]
    return [M[i][n] for i in range(n)]

def box_solution(P, K):
    """exact (fractions) solution (c, r) of the linear system of box K, or None; and whether it is strictly inside with r > 0."""
    P = [[int(x) for x in row] for row in P]; n = len(P); d = len(P[0])
    A = []; b = []
    for i in range(n):
        s = [1 if sum(1 for k in range(n) if P[k][j] < P[i][j]) < K[j] else -1 for j in range(d)]
        A.append(s + [-1]); b.append(sum(s[j] * P[i][j] for j in range(d)))
    sol = solve_frac(A, b)
    if sol is None: return None, False
    c, r = sol[:d], sol[d]
    ok = r > 0
    for j in range(d):
        col = sorted(P[i][j] for i in range(n))
        if K[j] > 0 and not c[j] > col[K[j] - 1]: ok = False
        if K[j] < n and not c[j] < col[K[j]]: ok = False
    # direct check of the sphere condition, independent of the box bookkeeping
    if ok: assert all(sum(abs(c[j] - P[i][j]) for j in range(d)) == r for i in range(n))
    return (c, r), ok

def py_count(P):
    n = len(P); d = len(P[0]); cnt = 0; boxes = []
    for K in itertools.product(range(n + 1), repeat=d):
        sol, ok = box_solution(P, K)
        if ok: cnt += 1; boxes.append(K)
    return cnt, boxes

def rand_config(d, R, rng):
    n = d + 1
    return np.stack([rng.choice(np.arange(-R, R + 1), size=n, replace=False) for _ in range(d)], axis=1).astype(np.int64)
