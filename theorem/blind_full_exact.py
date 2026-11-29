"""Exact exhaustive verification of shattering of P from the points alone (field P only).
Method: P[:d+1] is a monotone chain; for every permutation tau of the k middle
coordinates there is an l1-sphere through the d+1 chain points (blind_structure.sphere).
For each pattern e of the remaining points pick one tau realising e; for each pattern
s in {in,out}^(d+1) of the chain move the centre by +-eps in the coordinates dictated by
the triangular system.  EVERY resulting ball (c, r) is then re-checked from the definition
  in  <=>  sum_i |p_i - c_i| <= r
in exact integer arithmetic (everything scaled by SC), against ALL n points, with strict
margins, and the realised subset is recorded in a bitmap of size 2^n.
Shattered  <=>  bitmap full.  No float enters the decision.
usage: blind_full_exact.py [k ...]      (default 4 5 6 7 8)"""
import sys, itertools, time
import numpy as np
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from load_P import load_P
from blind_structure import sphere
from fractions import Fraction as F

SC = 4            # scale: all centres/radii are multiples of 1/4
EPS = F(1, 2)

def main(k):
    t0 = time.time()
    P = load_P(k); d = k+2; n = len(P); m = n-(d+1)
    chain = P[:d+1]; ext = P[d+1:]
    # 1. one tau per extras pattern (exact, Fractions)
    rep = {}
    for tau in itertools.permutations(range(1, k+1)):
        step = (0,)+tau+(k+1,)
        c, r = sphere(chain, step)
        bits = tuple(1 if sum(abs(c[i]-q[i]) for i in range(d)) < r else 0 for q in ext)
        if bits not in rep: rep[bits] = (step, c, r)
        if len(rep) == 2**m: break
    assert len(rep) == 2**m, (len(rep), 2**m)
    # 2. all chain patterns
    S = np.array(list(itertools.product((1, -1), repeat=d+1)), dtype=np.int64)  # +1 = in
    Pn = np.array(P, dtype=np.int64) * SC                                         # (n,d)
    assert int(np.abs(Pn).max()) * (d+2) * 4 < 2**62                               # overflow guard
    seen = np.zeros(2**n, dtype=np.uint8)
    weights = (1 << np.arange(n, dtype=np.int64))
    eps = int(EPS*SC)
    minmarg = None; nb = 0
    for bits, (step, c, r) in rep.items():
        C0 = np.array([int(x*SC) for x in c], dtype=np.int64); R0 = int(r*SC)
        assert all((x*SC).denominator == 1 for x in c) and (r*SC).denominator == 1
        coord_of_step = [None]*d
        for i, j in enumerate(step): coord_of_step[j] = i
        C = np.tile(C0, (S.shape[0], 1))
        dsum = np.zeros(S.shape[0], dtype=np.int64)
        for j in range(d):
            dc = eps*(S[:, j+1]-S[:, j])//2
            C[:, coord_of_step[j]] += dc; dsum += dc
        R = R0 + dsum + eps*S[:, 0]
        assert (R > 0).all()
        # direct exact evaluation against all n points
        D = np.abs(Pn[None, :, :] - C[:, None, :]).sum(axis=2)       # (2^(d+1), n)
        diff = D - R[:, None]
        assert (diff != 0).all()
        inside = diff < 0
        mm = int(np.abs(diff).min())
        minmarg = mm if minmarg is None else min(minmarg, mm)
        # intended target: chain pattern S, extras pattern bits
        tgt = np.concatenate([S > 0, np.tile(np.array(bits, dtype=bool), (S.shape[0], 1))], axis=1)
        assert (inside == tgt).all()
        idx = (inside.astype(np.int64) * weights[None, :]).sum(axis=1)
        assert (seen[idx] == 0).all()
        seen[idx] = 1; nb += S.shape[0]
    assert seen.all() and nb == 2**n
    print(f'k={k} d={d} n={n}: ALL 2^{n} = {2**n} subsets realised by explicit balls, exact check OK; '
          f'min |dist-r| = {F(minmarg, SC)}; #tau used {len(rep)}; {time.time()-t0:.1f}s', flush=True)

if __name__ == '__main__':
    if not all(a.isdigit() for a in sys.argv[1:]): sys.exit('usage: blind_full_exact.py [k ...]      (default 4 5 6 7 8)')
    for k in [int(a) for a in sys.argv[1:]] or [4, 5, 6, 7, 8]:
        main(k)
