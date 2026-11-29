# Independent exact verifier for compact "local" shattering certificates (knows nothing about chains / permutations).
# Input JSON: P (n integer points in R^d), entries: [{centre, radius, eps}], each centre/radius a sphere through exactly d+1 of the points.
# For every entry: B = points at distance exactly radius (must be d+1, transversal: sign matrix nonsingular, no zero coordinate difference);
# for every s in {+-1}^B the ball with centre c' and radius r' solving  r' - <sigma_i, c' - p_i> = eps * s_i  (i in B) is checked by direct
# exact distance computations against all n points; the realised subsets are collected and must be all 2^n.
# usage: verify_local.py cert.json [fraction_sample] [--seed S]   (second arg: also re-check that many random balls with pure Fractions;
#        --seed: seed of that sample, default 1)
import sys, json, random, argparse
from fractions import Fraction as F
from math import gcd
import numpy as np
ap = argparse.ArgumentParser(description="Exact verifier for local shattering certificates (points + one sphere per pattern of the extra points).")
ap.add_argument("cert"); ap.add_argument("fraction_sample", type=int, nargs="?", default=0)
ap.add_argument("--seed", type=int, default=1, help="seed of the pure-Fraction re-checks (default 1)")
ARGS = ap.parse_args()
J = json.load(open(ARGS.cert)); P = J["P"]; n = len(P); d = len(P[0])
def l1(a, b): return sum(abs(x - y) for x, y in zip(a, b))
def inverse(M):
    N = len(M); W = [[F(x) for x in r] + [F(int(i == j)) for j in range(N)] for i, r in enumerate(M)]
    for c in range(N):
        p = next(i for i in range(c, N) if W[i][c] != 0); W[c], W[p] = W[p], W[c]
        iv = 1 / W[c][c]; W[c] = [x * iv for x in W[c]]
        for i in range(N):
            if i != c and W[i][c] != 0: f = W[i][c]; W[i] = [x - f * y for x, y in zip(W[i], W[c])]
    return [r[N:] for r in W]
seen = np.zeros(1 << n, dtype=bool); nfrac = ARGS.fraction_sample; rnd = random.Random(ARGS.seed); fr_checked = 0
PA = np.array(P, dtype=np.int64)
for E in J["entries"]:
    c = [F(x) for x in E["centre"]]; r = F(E["radius"]); eps = F(E["eps"]); assert r > 0 and eps > 0
    dist = [l1(c, p) for p in P]; B = [i for i in range(n) if dist[i] == r]; O = [i for i in range(n) if dist[i] != r]
    assert len(B) == d + 1
    assert all(c[j] != P[i][j] for i in B for j in range(d))
    S = [[1 if c[j] > P[i][j] else -1 for j in range(d)] for i in B]
    Minv = inverse([S[a] + [-1] for a in range(d + 1)])           # unknowns (c, r):  sum_j S_aj c_j - r = sum_j S_aj p_aj - eps s_a
    den = 1
    for v in c + [r, eps] + [x for row in Minv for x in row]: den = den * v.denominator // gcd(den, v.denominator)
    Sc = den * eps.denominator
    SS = np.array([[1 if s >> a & 1 else -1 for a in range(d + 1)] for s in range(1 << (d + 1))], dtype=np.int64)
    INV = np.array([[int(x * den) for x in row] for row in Minv], dtype=np.int64)
    mult = eps * Sc / den; assert mult.denominator == 1
    DX = -(SS @ INV.T) * int(mult)
    C = np.array([int(x * Sc) for x in c], dtype=np.int64)[None, :] + DX[:, :d]; RR = int(r * Sc) + DX[:, d]
    assert np.abs(C).max() < 2 ** 61 and np.abs(PA).max() * Sc < 2 ** 61 and np.abs(RR).max() < 2 ** 61
    DIST = np.abs(C[:, None, :] - (PA * Sc)[None, :, :]).sum(axis=2)
    assert (DIST != RR[:, None]).all() and (RR > 0).all()
    INS = DIST < RR[:, None]
    masks = (INS * (1 << np.arange(n, dtype=np.int64))[None, :]).sum(axis=1)
    assert len(np.unique(masks)) == 1 << (d + 1)                  # all patterns of the d+1 points on the sphere, same pattern elsewhere
    seen[masks] = True
    for _ in range(nfrac // max(1, len(J["entries"])) + 1):       # pure-Fraction re-check of random balls (no numpy)
        s = rnd.randrange(1 << (d + 1)); sv = [1 if s >> a & 1 else -1 for a in range(d + 1)]
        x = [c[a] - eps * sum(Minv[a][b] * sv[b] for b in range(d + 1)) for a in range(d)]
        rr = r - eps * sum(Minv[d][b] * sv[b] for b in range(d + 1))
        mk = 0
        for i in range(n):
            di = l1(x, P[i]); assert di != rr
            if di < rr: mk |= 1 << i
        assert mk == int(masks[s]); fr_checked += 1
print(ARGS.cert.split("/")[-1], ": n=%d points in R^%d, %d spheres, realised subsets %d / %d -> shattered: %s ; Fraction re-checks: %d"
      % (n, d, len(J["entries"]), int(seen.sum()), 1 << n, bool(seen.all()), fr_checked))
