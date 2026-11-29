"""The printed parametrisation of the point set (the explicit parameters of the paper); the outputs call it "own construction".
d = k+2, coordinates 0, 1..k, k+1.
 chain  p_j = (A_j, g_j,...,g_j, beta_j), j=0..k+2
   g_0=0, g_j=3^j-1 (1<=j<=k+1), g_{k+2}=3^{k+1}
   steps: a_0 = 4k3^k+2k+1, b_0 = 1;
          b_j = 2k3^k, a_j = b_j + 2 - (2j-k)*2*3^j  (1<=j<=k);
          a_{k+1} = 1, b_{k+1} = k+2
 extras q_{B,t} = (q0, L on B' / 0 elsewhere, 0),  lambda=(2t-1)2^depth, L = 2*3^lambda,
   q0 = Dmax + Dmin + (L - 3^lambda) - |B'| L
 claims tested: for the permutation tau_x coded by x in {0,1}^m(k) the l1-sphere with centre
   (2k3^k, 3^{tau_x(i)}, beta_{k+1}+(2k+3)/2) passes through all chain points and contains q_{B,t} iff x_{B,t}=1;
   every one of the 2^(k+3+m) subsets is realised (explicit perturbation eps = 1/(2k+6)), exact arithmetic.
usage: own_construction.py exhaustive k... [--seed S] | sampled k N --seed S
       exhaustive: every subset; --seed only seeds the pure-Python spot check of 300 balls (default: k)
       sampled: N random bit vectors x, 4 chain patterns each, drawn with the seed S"""
import sys, itertools, random, time, argparse
from fractions import Fraction as F
import numpy as np
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from blind_structure import sphere

def m_of(k):
    return 0 if k < 2 else k//2 + m_of(k//2) + m_of(k - k//2)

def tests(k):
    out = []
    def rec(coords, depth):
        n = len(coords)
        if n < 2: return
        h = n//2
        for t in range(1, h+1): out.append((tuple(coords[:h]), depth, t))
        rec(coords[:h], depth+1); rec(coords[h:], depth+1)
    rec(list(range(1, k+1)), 0)
    return out

def tau_from_bits(k, x):
    """returns step[i] for i=0..k+1 (level of coordinate i)"""
    it = iter(x); step = [None]*(k+2); step[0] = 0; step[k+1] = k+1
    def rec(coords, levels):
        n = len(coords)
        if n == 1: step[coords[0]] = levels[0]; return
        h = n//2; lo = []; hi = []
        bits = [next(it) for _ in range(h)]
        for t in range(1, h+1):
            a, b = levels[2*t-2], levels[2*t-1]
            # bit 1: B' receives the UPPER level of the pair (no deficit -> q inside); bit 0: the lower one
            if bits[t-1]: lo.append(b); hi.append(a)
            else: lo.append(a); hi.append(b)
        if n % 2: hi.append(levels[n-1])
        rec(coords[:h], sorted(lo)); rec(coords[h:], sorted(hi))
    if k >= 1: rec(list(range(1, k+1)), list(range(1, k+1)))
    return tuple(step)

def build(k):
    u = [None] + [3**j for j in range(1, k+1)]
    g = [0] + [3**j - 1 for j in range(1, k+2)] + [3**(k+1)]
    a = [4*k*3**k + 2*k + 1] + [2*k*3**k + 2 - (2*j-k)*2*3**j for j in range(1, k+1)] + [1]
    b = [1] + [2*k*3**k]*k + [k+2]
    assert all(x > 0 for x in a+b)
    A = [0]; be = [0]
    for j in range(k+2): A.append(A[-1]+a[j]); be.append(be[-1]+b[j])
    chain = [tuple([A[j]] + [g[j]]*k + [be[j]]) for j in range(k+3)]
    ext = []; info = []
    for (Bp, depth, t) in tests(k):
        lam = (2*t-1)*2**depth; assert lam <= k-1
        L = 2*3**lam
        Dmax = sum(L - u[(2*tt-2)*2**depth + 1] for tt in range(1, t))
        Dmin = sum(L - u[2*tt*2**depth] for tt in range(1, t))
        gap = L - u[lam]; leak = Dmax - Dmin
        assert leak < gap
        q0 = Dmax + Dmin + gap - len(Bp)*L
        ext.append(tuple([q0] + [L if i in Bp else 0 for i in range(1, k+1)] + [0]))
        info.append((Bp, depth, t, lam, L, gap, leak))
    c0 = F(2*k*3**k); clast = be[k+1] + F(2*k+3, 2)
    return dict(k=k, d=k+2, chain=chain, ext=ext, P=chain+ext, u=u, c0=c0, clast=clast, info=info)

def centre(S, step):
    k = S['k']
    c, r = sphere(S['chain'], step)
    assert c[0] == S['c0'] and c[k+1] == S['clast'] and all(c[i] == S['u'][step[i]] for i in range(1, k+1))
    assert r == S['c0'] + S['clast'] + sum(S['u'][1:])
    return c, r

def ball(S, step, c, r, s, eps):
    """perturbed ball for chain pattern s (+1 in / -1 out)"""
    d = S['d']; cc = list(c); dsum = F(0)
    cos = [None]*d
    for i, j in enumerate(step): cos[j] = i
    for j in range(d):
        dc = eps*(s[j+1]-s[j])/2
        cc[cos[j]] += dc; dsum += dc
    return cc, r + dsum + eps*s[0]

def check_ball(P, c, r, target):
    mm = None
    for p, tg in zip(P, target):
        df = sum(abs(ci - pi) for ci, pi in zip(c, p)) - r
        if df == 0 or (df < 0) != bool(tg): return None
        mm = abs(df) if mm is None else min(mm, abs(df))
    return mm

def exhaustive(k, seed=None):
    t0 = time.time(); S = build(k); d = k+2; P = S['P']; n = len(P); m = len(S['ext']); assert m == m_of(k)
    eps = F(1, 2*k+6); SC = 2*(2*k+6)
    Pn = np.array(P, dtype=np.int64)*SC
    assert int(np.abs(Pn).max())*(d+2)*4 < 2**62
    Sg = np.array(list(itertools.product((1, -1), repeat=d+1)), dtype=np.int64)
    seen = np.zeros(2**n, dtype=np.uint8); w = (1 << np.arange(n, dtype=np.int64)); mmin = None
    for x in itertools.product((0, 1), repeat=m):
        step = tau_from_bits(k, x); c, r = centre(S, step)
        # extras pattern equals x, exactly, at the unperturbed sphere
        for q, bit in zip(S['ext'], x):
            df = sum(abs(ci-qi) for ci, qi in zip(c, q)) - r
            assert (df < 0) == bool(bit) and abs(df) >= 3
        C = np.tile(np.array([int(v*SC) for v in c], dtype=np.int64), (Sg.shape[0], 1)); e = int(eps*SC)
        cos = [None]*d
        for i, j in enumerate(step): cos[j] = i
        dsum = np.zeros(Sg.shape[0], dtype=np.int64)
        for j in range(d):
            dc = e*(Sg[:, j+1]-Sg[:, j])//2; C[:, cos[j]] += dc; dsum += dc
        R = int(r*SC) + dsum + e*Sg[:, 0]
        diff = np.abs(Pn[None]-C[:, None, :]).sum(axis=2) - R[:, None]
        assert (diff != 0).all()
        ins = diff < 0
        tgt = np.concatenate([Sg > 0, np.tile(np.array(x, dtype=bool), (Sg.shape[0], 1))], axis=1)
        assert (ins == tgt).all()
        idx = (ins.astype(np.int64)*w[None]).sum(axis=1); assert (seen[idx] == 0).all(); seen[idx] = 1
        mm = int(np.abs(diff).min()); mmin = mm if mmin is None else min(mmin, mm)
    assert seen.all()
    # pure-python spot check of the numpy arithmetic
    rnd = random.Random(k if seed is None else seed)
    for _ in range(300):
        x = tuple(rnd.randint(0, 1) for _ in range(m)); s = tuple(rnd.choice((1, -1)) for _ in range(d+1))
        step = tau_from_bits(k, x); c, r = centre(S, step); cc, rr = ball(S, step, c, r, s, eps)
        assert check_ball(P, cc, rr, [v > 0 for v in s] + list(x)) is not None
    print(f'own construction k={k} d={d} n={n} (=d+1+m(d-2), m={m}): all 2^{n}={2**n} subsets realised, exact; '
          f'min margin {F(mmin, SC)}; {time.time()-t0:.1f}s', flush=True)

def sampled(k, N, seed):
    t0 = time.time(); S = build(k); d = k+2; P = S['P']; n = len(P); m = len(S['ext']); assert m == m_of(k)
    eps = F(1, 2*k+6); rnd = random.Random(seed); mmin = None; distinct = set()
    for it in range(N):
        if it == 0: x = (0,)*m
        elif it == 1: x = (1,)*m
        else: x = tuple(rnd.randint(0, 1) for _ in range(m))
        step = tau_from_bits(k, x); assert sorted(step) == list(range(k+2)); distinct.add(step)
        c, r = centre(S, step)
        for rep in range(4):
            s = tuple(rnd.choice((1, -1)) for _ in range(d+1)) if rep else ((1,)*(d+1) if it % 2 else (-1,)*(d+1))
            cc, rr = ball(S, step, c, r, s, eps)
            mm = check_ball(P, cc, rr, [v > 0 for v in s] + list(x))
            assert mm is not None and rr > 0, (k, x, s)
            mmin = mm if mmin is None else min(mmin, mm)
    print(f'own construction k={k} d={d} n={n} (m={m}): sampled {N} bit-vectors x (distinct tau {len(distinct)}), 4 chain patterns each: '
          f'{4*N} balls exact OK; min margin {mmin}; max |coordinate| {max(abs(v) for p in P for v in p)}; {time.time()-t0:.1f}s', flush=True)

if __name__ == '__main__':
    ap = argparse.ArgumentParser(description='Printed parametrisation: construction and exact verification.')
    sub = ap.add_subparsers(dest='mode', required=True)
    pe = sub.add_parser('exhaustive', help='every subset, for each k given'); pe.add_argument('k', type=int, nargs='+')
    pe.add_argument('--seed', type=int, default=None, help='seed of the pure-Python spot check (default: k)')
    ps = sub.add_parser('sampled', help='N random bit vectors, 4 chain patterns each'); ps.add_argument('k', type=int); ps.add_argument('N', type=int)
    ps.add_argument('--seed', type=int, required=True, help='seed of the sample')
    args = ap.parse_args()
    if args.mode == 'exhaustive':
        for k in args.k: exhaustive(k, args.seed)
    else:
        sampled(args.k, args.N, args.seed)
