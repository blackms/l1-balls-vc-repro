"""Search for 6 points of R^3 shattered by l1-balls (second search, independent of vc_search.py), exact certificate.
Search: hill-climb on #subsets realised as 'nearest-t' prefixes over a fixed sample of centres (float, numpy).
Certificate: for each of the 64 subsets a rational centre and radius, checked with Fractions.
Deterministic for a given seed (seed 1 finds the stored set at iteration 1191).
usage: small_d3.py [--seed S ...] [--outdir DIR]      (seeds are tried in order until one succeeds; default --seed 1;
       the certificate is written to DIR/own_d3_n6_seed<S>.json, DIR default '.')"""
import sys, os, random, itertools, json, argparse
import numpy as np
from fractions import Fraction as F

def patterns(P, C):
    D = np.abs(C[:, None, :] - P[None, :, :]).sum(axis=2)       # (m, n)
    order = np.argsort(D, axis=1, kind='stable')
    Ds = np.take_along_axis(D, order, axis=1)
    n = P.shape[0]
    found = {0: None}
    acc = np.zeros(C.shape[0], dtype=np.int64)
    for t in range(n):
        acc = acc | (1 << order[:, t])
        gap = (Ds[:, t+1] - Ds[:, t]) if t+1 < n else np.full(C.shape[0], 1e9)
        ok = gap > 0.25
        vals, idx = np.unique(acc[ok], return_index=True)
        ci = np.nonzero(ok)[0][idx]
        for v, i in zip(vals.tolist(), ci.tolist()):
            if v not in found: found[v] = (i, t)
    return found

def exact_cert(P, C, found):
    n = len(P); cert = {}
    for mask in range(2**n):
        if mask == 0:
            c = [F(10**6)]*3; r = F(1)
        else:
            if mask not in found: return None
            i, t = found[mask]
            c = [F(float(x)) for x in C[i]]
            dist = sorted(sum(abs(c[j]-p[j]) for j in range(3)) for p in P)
            r = (dist[t] + (dist[t+1] if t+1 < n else dist[t]+2))/2
        ins = 0
        for a, p in enumerate(P):
            dd = sum(abs(c[j]-F(p[j])) for j in range(3))
            if dd == r: return None
            if dd < r: ins |= 1 << a
        if ins != mask or r <= 0: return None
        cert[mask] = ([str(x) for x in c], str(r))
    return cert

def main(seed, R=12, iters=4000, outdir='.'):
    rnd = random.Random(seed); rng = np.random.default_rng(seed)
    g = np.arange(-3*R, 3*R+0.01, 1.5) + 0.37
    C = np.array(list(itertools.product(g, g, g)))
    far = rng.normal(size=(20000, 3)); far = far/np.abs(far).sum(axis=1)[:, None]*rng.uniform(3*R, 40*R, size=(20000, 1))
    C = np.concatenate([C, far, rng.uniform(-2*R, 2*R, size=(100000, 3))])
    P = [[rnd.randint(-R, R) for _ in range(3)] for _ in range(6)]
    best = len(patterns(np.array(P, float), C))
    for it in range(iters):
        Q = [p[:] for p in P]
        i = rnd.randrange(6); j = rnd.randrange(3)
        if rnd.random() < 0.3: Q[i] = [rnd.randint(-R, R) for _ in range(3)]
        else: Q[i][j] = max(-R, min(R, Q[i][j] + rnd.choice([-3, -2, -1, 1, 2, 3])))
        sc = len(patterns(np.array(Q, float), C))
        if sc >= best:
            P, best = Q, sc
            if best == 64:
                found = patterns(np.array(P, float), C)
                cert = exact_cert(P, C, found)
                if cert is not None:
                    print('seed', seed, 'iter', it, 'SHATTERED 6 points in R^3 (exact):', P, flush=True)
                    json.dump({'P': P, 'cert': cert}, open(os.path.join(outdir, f'own_d3_n6_seed{seed}.json'), 'w'))
                    return P
    print('seed', seed, 'best', best, P, flush=True)
    return None

if __name__ == '__main__':
    ap = argparse.ArgumentParser(description='Search for a shattered 6-point set of R^3 with an exact certificate.')
    ap.add_argument('--seed', type=int, action='append', help='seed(s), tried in order (default 1)')
    ap.add_argument('--outdir', default='.', help='directory of the certificate file')
    args = ap.parse_args()
    for s in (args.seed or [1]):
        if main(s, outdir=args.outdir) is not None: break
