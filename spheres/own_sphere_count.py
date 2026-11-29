"""Second exact count of transversal circumscribed l1-spheres of d+1 points of R^d (shares no code with spheres.c / sphlib.py).
Box K in {1..d}^d: K_j = number of points below c_j in coordinate j.  Float batch solve as a filter,
then every candidate (and every near-boundary box) is decided exactly with Fractions.
usage: own_sphere_count.py table DMAX | own_sphere_count.py jitter k [k ...] [--seed S]
       table: recount of the stored configurations data/spheres/sph_d*.jsonl for d <= DMAX
       jitter: chain of data/alt_parametrisation/lift_k{k}.json, three random jitters drawn with the seed S + k (default S = 0)"""
import sys, os, json, itertools, glob, math, random, argparse
HERE = os.path.dirname(os.path.abspath(__file__))
import numpy as np
from fractions import Fraction as F
sys.path.insert(0, os.path.join(HERE, os.pardir, 'theorem'))

def frac_solve(M, b):
    n = len(M); W = [[F(x) for x in r]+[F(y)] for r, y in zip(M, b)]
    for c in range(n):
        p = next((i for i in range(c, n) if W[i][c] != 0), None)
        if p is None: return None
        W[c], W[p] = W[p], W[c]; iv = 1/W[c][c]; W[c] = [x*iv for x in W[c]]
        for i in range(n):
            if i != c and W[i][c] != 0:
                f = W[i][c]; W[i] = [x-f*y for x, y in zip(W[i], W[c])]
    return [W[i][n] for i in range(n)]

def count(P, chunk=200000):
    P = [[F(v) for v in p] for p in P]; d = len(P[0]); assert len(P) == d+1
    srt = [sorted(p[j] for p in P) for j in range(d)]
    assert all(len(set(s)) == d+1 for s in srt), 'coordinates not distinct'
    rank = np.array([[srt[j].index(p[j]) for j in range(d)] for p in P])            # (d+1, d)
    Pf = np.array([[float(v) for v in p] for p in P]); lo = np.array([[float(srt[j][t]) for t in range(d+1)] for j in range(d)])
    scale = np.abs(Pf).max()+1
    total = 0; spheres = []
    it = itertools.product(range(1, d+1), repeat=d)
    while True:
        Ks = np.array(list(itertools.islice(it, chunk)))
        if len(Ks) == 0: break
        S = np.where(rank[None, :, :] < Ks[:, None, :], 1.0, -1.0)                 # (N, d+1, d)
        M = np.concatenate([S, -np.ones((len(Ks), d+1, 1))], axis=2)
        b = (S*Pf[None]).sum(axis=2)
        det = np.linalg.det(M); good = np.abs(det) > 0.5
        idx = np.nonzero(good)[0]
        sol = np.linalg.solve(M[idx], b[idx][:, :, None])[:, :, 0]
        c = sol[:, :d]
        lows = lo[np.arange(d)[None, :], Ks[idx]-1]; highs = lo[np.arange(d)[None, :], Ks[idx]]
        tol = 1e-6*scale
        cand = ((c > lows-tol) & (c < highs+tol)).all(axis=1)
        for ii in idx[cand]:
            K = Ks[ii].tolist()
            Sx = [[1 if rank[i][j] < K[j] else -1 for j in range(d)] for i in range(d+1)]
            x = frac_solve([Sx[i]+[-1] for i in range(d+1)], [sum(Sx[i][j]*P[i][j] for j in range(d)) for i in range(d+1)])
            if x is None: continue
            if all(srt[j][K[j]-1] < x[j] < srt[j][K[j]] for j in range(d)):
                r = x[d]; assert r > 0 and all(sum(abs(x[j]-p[j]) for j in range(d)) == r for p in P)
                total += 1; spheres.append((K, x))
    return total, spheres

if __name__ == '__main__':
    ap = argparse.ArgumentParser(description='Exact count of transversal circumscribed l1-spheres (second program).')
    ap.add_argument('mode', choices=['table', 'jitter']); ap.add_argument('values', type=int, nargs='+', help='table: DMAX; jitter: k [k ...]')
    ap.add_argument('--seed', type=int, default=0, help='jitter: the trials for k use the seed S + k (default S = 0)')
    args = ap.parse_args()
    if args.mode == 'table' and len(args.values) != 1: ap.error('table takes exactly one value, DMAX')
    mode = args.mode
    if mode == 'table':
        best = {}
        for fn in sorted(glob.glob(os.path.join(HERE, os.pardir, 'data', 'spheres', 'sph_d*.jsonl'))):
            for line in open(fn):
                try: o = json.loads(line)
                except Exception: continue
                if o.get('final') and o.get('exact') is not None and o['exact'] > best.get(o['d'], (0, None, None))[0]:
                    best[o['d']] = (o['exact'], o['P'], fn.split('/')[-1])
        for d in sorted(best):
            if d > args.values[0]: continue
            cl, P, fn = best[d]; n, _ = count(P)
            print(f'd={d}: stored count {cl} spheres ({fn}); own exact count {n}; (d-2)!={math.factorial(d-2)}; d^d={d**d}', flush=True)
    elif mode == 'jitter':
        from load_P import load_P
        for k in args.values:
            P = load_P(k)[:k+3]; rnd = random.Random(args.seed + k)
            n0 = None
            for trial in range(3):
                Q = [[F(v) + F(rnd.randint(-40, 40), 1000) for v in p] for p in P]
                n, sph = count(Q)
                print(f'k={k} d={k+2}: chain of lift_k{k} with random jitter (|.|<=1/25 per coordinate, trial {trial}): transversal circumscribed spheres = {n}; k! = {math.factorial(k)}', flush=True)
