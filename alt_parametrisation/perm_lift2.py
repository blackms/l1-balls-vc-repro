# Permutohedron lift (large cases): from (h, Q, theta) onto {0,1}^m over S_k build n = k+3+m points in R^{k+2} and a compact
# "local" certificate: for each of the 2^m patterns on the extra points one sphere through the k+3 base points (centre, radius, eps);
# around that sphere all 2^{k+3} patterns of the base points are realised by the centres  c - eps * A^{-1} s.
# Exhaustive exact check of all 2^n subsets is done here in int64 (scaled integers, overflow-guarded) and, independently, by verify_local.py.
# usage: perm_lift2.py solution.json out_cert.json
import sys, json, itertools, time, math
from fractions import Fraction as F
import numpy as np
if len(sys.argv) != 3: sys.exit("usage: perm_lift2.py solution.json out_cert.json      (solution.json = output of butterfly/butterfly.py)")
sol = json.load(open(sys.argv[1])); h = sol["h"]; Q = sol["Q"]; theta = sol["theta"]; k = len(h); m = len(Q); d = k + 2
g = [2 * x + 4 for x in h]
om = [g[i + 1] - g[i] for i in range(k - 1)] + [4]
assert all(w > 1 for w in om) and g[0] > 1
A = 10 * k * max(om) + 100
Delta = [[0] * d for _ in range(d)]
Delta[0] = [10 * (k * g[0] + A) + 1000] + [g[0] - 1] * k + [1]
for i in range(1, k + 1):
    w = om[i - 1]; Delta[i] = [A + (k - 2 * i) * w + 2] + [w] * k + [A]
Delta[d - 1] = [1] + [3] * k + [10 * (3 * k + 1) + 100]
assert all(x > 0 for row in Delta for x in row)
base = [[0] * d]
for i in range(d): base.append([a + b for a, b in zip(base[-1], Delta[i])])
def l1(a, b): return sum(abs(x - y) for x, y in zip(a, b))
def solve(M, b):
    n = len(M); M = [[F(x) for x in r] + [F(y)] for r, y in zip(M, b)]
    for c in range(n):
        p = next(i for i in range(c, n) if M[i][c] != 0); M[c], M[p] = M[p], M[c]
        iv = 1 / M[c][c]; M[c] = [x * iv for x in M[c]]
        for i in range(n):
            if i != c and M[i][c] != 0: f = M[i][c]; M[i] = [x - f * y for x, y in zip(M[i], M[c])]
    return [M[i][n] for i in range(n)]
# level-ordered system (the same for every permutation): column l = the coordinate placed at level l, sign + iff i <= l
SL = [[1 if i <= l else -1 for l in range(d)] for i in range(d + 1)]
ML = [SL[i] + [-1] for i in range(d + 1)]
ident = list(range(k))
x0 = solve(ML, [sum(SL[i][l] * base[i][l] for l in range(d)) for i in range(d + 1)])     # identity permutation: coordinate l at level l
c_b, c_a, R = x0[0], x0[d - 1], x0[d]
assert [x0[l] for l in range(1, k + 1)] == g
inv_cols = [solve(ML, [1 if a == i else 0 for a in range(d + 1)]) for i in range(d + 1)]  # inv_cols[i][a] = (ML^{-1})[a][i]
extra = []
for i in range(m):
    qm = [2 * x + 4 for x in Q[i]]; q0 = 4 * theta[i] - sum(qm); assert q0 < c_b
    extra.append([q0] + qm + [0])
P = base + extra; n = len(P)
# one permutation per pattern of the extra points (integer deficits)
H = np.array(h, dtype=np.int64); Qa = np.array(Q, dtype=np.int64); TH = np.array(theta, dtype=np.int64)
pat = {}
for tau in itertools.permutations(range(k)):
    D = np.maximum(Qa - H[list(tau)][None, :], 0).sum(axis=1)
    assert (D != TH).all()
    pat.setdefault(int(((D < TH) * (1 << np.arange(m))).sum()), tau)
    if len(pat) == 1 << m: break
assert len(pat) == 1 << m, "tests not onto"
# exhaustive exact verification, vectorised over the 2^{d+1} base patterns
e_exp = 3; eps = F(1, 2 ** e_exp)
den = 1
for v in [c_b, c_a, R, eps] + [x for col in inv_cols for x in col]: den = den * v.denominator // math.gcd(den, v.denominator)
Sc = den * eps.denominator
SS = np.array([[1 if s >> i & 1 else -1 for i in range(d + 1)] for s in range(1 << (d + 1))], dtype=np.int64)          # (2^{d+1}, d+1)
INV = np.array([[int(inv_cols[i][a] * den) for i in range(d + 1)] for a in range(d + 1)], dtype=np.int64)               # den * ML^{-1}
DX = -(SS @ INV.T) * int(eps * Sc / den)                                                                              # Sc * (-eps * ML^{-1} s), level order
assert int(eps * Sc / den) * den == eps * Sc
PSc = np.array(P, dtype=np.int64) * Sc
seen = np.zeros(1 << n, dtype=bool); t0 = time.time(); entries = []
basebits = (1 << np.arange(d + 1)).astype(np.int64)
for me, tau in sorted(pat.items()):
    level = [0] + [t + 1 for t in tau] + [d - 1]
    c = [c_b] + [F(g[t]) for t in tau] + [c_a]
    assert all(l1(c, p) == R for p in base)                                    # sphere through the base points (exact)
    C = np.array([int(x * Sc) for x in c], dtype=np.int64)[None, :] + DX[:, level]
    RR = int(R * Sc) + DX[:, d]
    assert np.abs(C).max() < 2 ** 61 and np.abs(PSc).max() < 2 ** 61
    DIST = np.abs(C[:, None, :] - PSc[None, :, :]).sum(axis=2)                 # (2^{d+1}, n) exact integers
    assert (DIST != RR[:, None]).all()
    INS = DIST < RR[:, None]
    assert (INS[:, :d + 1] == (SS > 0)).all(), "base pattern mismatch"
    assert (INS[:, d + 1:] == np.array([bool(me >> i & 1) for i in range(m)])[None, :]).all(), "extra pattern changed"
    masks = (INS[:, :d + 1] * basebits[None, :]).sum(axis=1) + (me << (d + 1))
    assert not seen[masks].any(); seen[masks] = True
    entries.append({"ext_mask": me, "centre": [str(x) for x in c], "radius": str(R), "eps": str(eps)})
assert seen.all()
print("k=%d m=%d : n=%d points in R^%d ; %d spheres used (radius %s) ; all %d subsets realised (exact int64 check, %.1fs)"
      % (k, m, n, d, len(pat), R, 1 << n, time.time() - t0))
json.dump({"d": d, "n": n, "n_base": d + 1, "P": P, "entries": entries}, open(sys.argv[2], "w"))
