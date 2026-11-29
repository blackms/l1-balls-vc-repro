# Co-monotone chains p_0 < p_1 < ... < p_d (coordinatewise): circumscribed l1-spheres <-> orderings (j_0..j_{d-1}) of the coordinates with
#   w_i({j_{i+1},...,j_{d-1}}) < w_i([d])/2 < w_i({j_i,...,j_{d-1}})   for every level i,   w_i = p_{i+1} - p_i  (weighted-median chains).
# Construction with (d-2)! spheres: coordinate 0 dominant at level 0, coordinate d-1 dominant at level d-1, middle coordinates equal.
# usage: comonotone.py DMAX DEXACT [--seed S]      (d = 2..DMAX; exact box count in C for d <= DEXACT; seed of the jitter, default 0)
import sys, itertools, math, time, argparse, numpy as np
from fractions import Fraction as F
from sphlib import *
def chain_config(d, jitter=0, rng=None):
    W = np.zeros((d, d), dtype=np.int64)
    for i in range(d):
        if i == 0: W[i] = 1; W[i, 0] = 2 * d
        elif i == d - 1: W[i] = 1; W[i, d - 1] = 2 * d
        else:
            W[i, 1:d - 1] = 2; W[i, d - 1] = 2 * d; W[i, 0] = 4 * d - 2 - 4 * i
    W = W * 1000
    if jitter: W = W + rng.integers(-jitter, jitter + 1, size=W.shape)
    P = np.zeros((d + 1, d), dtype=np.int64)
    for i in range(d): P[i + 1] = P[i] + W[i]
    return P, W
def perm_count(W):
    d = W.shape[0]; cnt = 0; good = []
    half = [F(int(W[i].sum()), 2) for i in range(d)]
    for tau in itertools.permutations(range(d)):
        ok = True
        for i in range(d):
            a = sum(int(W[i, j]) for j in tau[i + 1:])
            if not (a < half[i] < a + int(W[i, tau[i]])): ok = False; break
        if ok: cnt += 1; good.append(tau)
    return cnt, good
if __name__ == "__main__":
    ap = argparse.ArgumentParser(description="Circumscribed l1-spheres of co-monotone chains with jittered increments.")
    ap.add_argument("dmax", type=int); ap.add_argument("dexact", type=int)
    ap.add_argument("--seed", type=int, default=0, help="seed of the jitter of the increments (default 0)")
    args = ap.parse_args()
    rng = np.random.default_rng(args.seed)
    for d in range(2, args.dmax + 1):
        P, W = chain_config(d, jitter=40, rng=rng)
        pc, good = perm_count(W) if d <= 9 else (None, None)
        t0 = time.time(); e, ns = exact_count(P) if d <= args.dexact else (None, None)
        # independent exact verification (fractions) of every sphere predicted by the permutation model
        ver = 0
        if good is not None and d <= 8:
            for tau in good:
                K = [0] * d
                for i, j in enumerate(tau): K[j] = i + 1
                sol, ok = box_solution(P.tolist(), K); ver += ok
        print("d=%d  (d-2)!=%d  permutation model=%s  exact box count=%s  fractions-verified spheres=%d  [%.1fs]" % (d, math.factorial(max(d - 2, 0)), pc, e, ver, time.time() - t0), flush=True)
        if d == 7: print("   P =", P.tolist())
