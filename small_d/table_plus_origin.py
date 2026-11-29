# VC(B(1,3)) >= 6: (i) the 5-point table of arXiv:2611.13337 (depth-0 balls, margin 1) + the origin; (ii) a random search
# for a further 6-point set (hill-climb, then MILP + exact check).
# usage: table_plus_origin.py [--seed S]      (seed of part (ii), default 0)
import sys, os, random, itertools, argparse
from fractions import Fraction as F
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, "theorem"))
from milp_lib import ShatterMILP, exact_check
ap = argparse.ArgumentParser(description="Six shattered points of R^3: the published 5-point table plus the origin; a random search.")
ap.add_argument("--seed", type=int, default=0, help="seed of the random search of part (ii) (default 0)")
ARGS = ap.parse_args()
import numpy as np

X = [(24, 32, -47), (37, 27, 6), (31, -8, -41), (2, -12, -12), (-24, 15, -11)]
half = F(1, 2)
tab = {(): (-2, 0, 0), (1,): (0, 13, -39), (2,): (27, 13, 98), (3,): (31, -2, -8), (4,): (2, -102, -16),
       (5,): (-102, 14, 0), (1, 2): (24, 98, -3), (1, 3): (-2, 6, -102), (1, 4): (2, 13, -37), (1, 5): (-2, 98, -37),
       (2, 3): (36, -8, -2), (2, 4): (23, 13, -14), (2, 5): (F(39, 2), 16, F(-21, 2)), (3, 4): (25, -102, -17),
       (3, 5): (-17, 0, -43), (4, 5): (-26, -14, -13), (1, 2, 3, 4, 5): (98, 98, -102), (2, 3, 4, 5): (98, 15, -12),
       (1, 3, 4, 5): (5, 98, -102), (1, 2, 4, 5): (19, 17, -18), (1, 2, 3, 5): (99, 99, F(-21, 2)),
       (1, 2, 3, 4): (98, -102, -102), (3, 4, 5): (-102, -12, -42), (2, 4, 5): (9, 28, -13),
       (2, 3, 5): (99, 15, F(-21, 2)), (2, 3, 4): (37, -3, -14), (1, 4, 5): (2, 98, -20), (1, 3, 5): (-2, 13, -102),
       (1, 3, 4): (18, -14, -102), (1, 2, 5): (F(19, 2), 99, F(-21, 2)), (1, 2, 4): (23, 13, -16),
       (1, 2, 3): (99, 99, F(-19, 2))}
assert len(tab) == 32


def l1(a, b):
    return sum(abs(F(x) - F(y)) for x, y in zip(a, b))


ok5 = 0; minmargin = None
for I, c in tab.items():
    r = l1(c, (0, 0, 0))
    good = all((l1(c, X[i - 1]) <= r - 1) if i in I else (l1(c, X[i - 1]) >= r + 1) for i in range(1, 6))
    ok5 += good
    mm = min(abs(l1(c, X[i - 1]) - r) for i in range(1, 6))
    minmargin = mm if minmargin is None else min(minmargin, mm)
print("paper table: subsets with margin>=1 at depth 0:", ok5, "/32; min |dist-r| =", minmargin)
# six points = table points + origin; radius ||c|| + 1/2 includes origin, ||c|| - 1/2 excludes it.
P6 = X + [(0, 0, 0)]
ok6 = 0
for I, c in tab.items():
    for inc0 in (0, 1):
        r = l1(c, (0, 0, 0)) + (half if inc0 else -half)
        assert r > 0
        want = set(I) | ({6} if inc0 else set())
        got = {i + 1 for i, p in enumerate(P6) if l1(c, p) <= r}
        gotopen = {i + 1 for i, p in enumerate(P6) if l1(c, p) < r}
        ok6 += (got == want == gotopen)
print("six points (table + origin): exact subsets realised, closed and open:", ok6, "/64")

# (ii) search: random integer 6-point sets in R^3, hill-climb on #patterns over random balls, then MILP + exact.
rng = np.random.default_rng(ARGS.seed)


def npat(P, C, R):
    D = np.abs(C[:, None, :] - P[None, :, :]).sum(2)  # balls x points
    best = set()
    for rad in R:
        bits = (D <= rad[:, None]).astype(np.int64) @ (1 << np.arange(P.shape[0]))
        best.update(bits.tolist())
    return best


def score(P, nb=6000):
    C = rng.uniform(-60, 60, size=(nb, 3))
    D = np.abs(C[:, None, :] - P[None, :, :]).sum(2)
    pats = set()
    Ds = np.sort(D, axis=1)
    # radii between consecutive sorted distances realise all "prefix" patterns for this centre
    order = np.argsort(D, axis=1)
    w = (1 << order.astype(np.int64))
    pre = np.cumsum(w, axis=1)
    pats.update(pre.ravel().tolist())
    pats.add(0)
    return pats


found = None
for restart in range(40):
    P = rng.integers(-20, 21, size=(6, 3)).astype(float)
    s = len(score(P))
    for it in range(1500):
        Q = P.copy()
        i = rng.integers(6)
        Q[i] += rng.integers(-4, 5, size=3)
        t = len(score(Q))
        if t >= s:
            P, s = Q, t
        if s == 64:
            break
    print("restart", restart, "patterns by sampling:", s, flush=True)
    if s >= 62:
        Pi = [tuple(int(x) for x in p) for p in P]
        if len(set(Pi)) < 6:
            continue
        S = ShatterMILP(Pi)
        okc = 0
        for mask in range(64):
            st, c, r = S.solve(mask, 1e-2)
            if st == "feasible":
                h, cq, rq = exact_check(Pi, mask, c, denom=10 ** 6)
                okc += (h > 0)
        print("   MILP+exact:", okc, "/64 for", Pi, flush=True)
        if okc == 64:
            found = Pi
            break
print("OWN 6-point shattered set in R^3:", found)
