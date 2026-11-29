# Sampled exact check (pure Python integers / Fractions, no numpy) of the permutohedron lift for k too large for exhaustive
# verification: for random subsets T of the n = k+3+m points, the ball prescribed by the construction (sphere of the butterfly
# permutation for T's trace on the extra points, perturbed by -eps * A^{-1} s for T's trace on the base points) is checked by
# direct distance computations against all n points.
# usage: perm_lift_sample.py k samples [--seed S]      (default seed 11)
import sys, os, random, argparse
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, "butterfly"))
from fractions import Fraction as F
from butterfly import build
from butterfly_sample import perm_from_bits


def l1(a, b):
    return sum(abs(x - y) for x, y in zip(a, b))


def solve(M, b):
    n = len(M); M = [[F(x) for x in r] + [F(y)] for r, y in zip(M, b)]
    for c in range(n):
        p = next(i for i in range(c, n) if M[i][c] != 0); M[c], M[p] = M[p], M[c]
        iv = 1 / M[c][c]; M[c] = [x * iv for x in M[c]]
        for i in range(n):
            if i != c and M[i][c] != 0:
                f = M[i][c]; M[i] = [x - f * y for x, y in zip(M[i], M[c])]
    return [M[i][n] for i in range(n)]


ap = argparse.ArgumentParser(description="Sampled exact check of the alternative parametrisation for large k.")
ap.add_argument("k", type=int); ap.add_argument("samples", type=int)
ap.add_argument("--seed", type=int, default=11, help="seed of the random subsets (default 11)")
args = ap.parse_args()
k = args.k; N = args.samples; rnd = random.Random(args.seed)
h, tests = build(k); m = len(tests); d = k + 2
Q = [t[0] for t in tests]; theta = [t[1] for t in tests]
g = [2 * x + 4 for x in h]
om = [g[i + 1] - g[i] for i in range(k - 1)] + [4]
A = 10 * k * max(om) + 100
Delta = [[0] * d for _ in range(d)]
Delta[0] = [10 * (k * g[0] + A) + 1000] + [g[0] - 1] * k + [1]
for i in range(1, k + 1):
    w = om[i - 1]; Delta[i] = [A + (k - 2 * i) * w + 2] + [w] * k + [A]
Delta[d - 1] = [1] + [3] * k + [10 * (3 * k + 1) + 100]
assert all(x > 0 for row in Delta for x in row)
base = [[0] * d]
for i in range(d):
    base.append([a + b for a, b in zip(base[-1], Delta[i])])
SL = [[1 if i <= l else -1 for l in range(d)] for i in range(d + 1)]
ML = [SL[i] + [-1] for i in range(d + 1)]
x0 = solve(ML, [sum(SL[i][l] * base[i][l] for l in range(d)) for i in range(d + 1)])
c_b, c_a, R = x0[0], x0[d - 1], x0[d]
assert [x0[l] for l in range(1, k + 1)] == g
inv_cols = [solve(ML, [1 if a == i else 0 for a in range(d + 1)]) for i in range(d + 1)]
extra = []
for i in range(m):
    qm = [2 * x + 4 for x in Q[i]]; q0 = 4 * theta[i] - sum(qm); assert q0 < c_b
    extra.append([q0] + qm + [0])
P = base + extra; n = len(P); eps = F(1, 8); ok = 0
for _ in range(N):
    bits = [rnd.randrange(2) for _ in range(m)]; s = [rnd.choice([-1, 1]) for _ in range(d + 1)]
    tau = perm_from_bits(bits, k, m); level = [0] + [t + 1 for t in tau] + [d - 1]
    c = [c_b] + [F(g[t]) for t in tau] + [c_a]
    assert all(l1(c, p) == R for p in base)
    dx = [-eps * sum(inv_cols[i][a] * s[i] for i in range(d + 1)) for a in range(d + 1)]      # level order
    cc = [c[j] + dx[level[j]] for j in range(d)]; rr = R + dx[d]
    want = [si > 0 for si in s] + [bool(b) for b in bits]
    for i in range(n):
        di = l1(cc, P[i]); assert di != rr
        assert (di < rr) == want[i], ("mismatch", i)
    ok += 1
print("k=%d m=%d : n=%d points in R^%d ; %d random subsets, all realised exactly by the prescribed balls (radius ~ %d)" % (k, m, n, d, ok, int(R)))
