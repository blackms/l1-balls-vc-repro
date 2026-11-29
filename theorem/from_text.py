# Implementation written from the text of the paper alone (definition of the point set, the permutation coded by a bit
# vector, the perturbed ball). It shares no code with any other program of the package. Pure Python ints/Fractions.
# usage: from_text.py all k | from_text.py sample k N [--seed S]      (the sample for k is drawn with the seed S + k; default S = 20261129)
import sys, random, time, itertools, argparse
from fractions import Fraction as F
def m_of(k): return sum(bin(i).count('1') for i in range(k))
def build(k):
    u = {j: 3**j for j in range(1, k+1)}
    g = [0] + [3**j - 1 for j in range(1, k+2)] + [3**(k+1)]
    gam = [g[j+1]-g[j] for j in range(k+2)]
    a = [4*k*3**k + 2*k + 1] + [2*k*3**k + 2 - (2*j-k)*gam[j] for j in range(1, k+1)] + [1]
    b = [1] + [2*k*3**k]*k + [k+2]
    assert all(v > 0 for v in a+b)
    chain = []; A = 0; be = 0
    for j in range(k+3):
        chain.append([A] + [g[j]]*k + [be])
        if j < k+2: A += a[j]; be += b[j]
    beta_k1 = sum(b[:k+1])
    tests = []   # (B, Bp, delta, t)
    def rec(B, delta):
        n = len(B)
        if n < 2: return
        Bp, Bpp = B[:n//2], B[n//2:]
        for t in range(1, n//2+1): tests.append((tuple(B), tuple(Bp), delta, t))
        rec(Bp, delta+1); rec(Bpp, delta+1)
    rec(list(range(1, k+1)), 0)
    extras = []
    for (B, Bp, delta, t) in tests:
        lam = (2*t-1)*2**delta; assert 1 <= lam <= k-1
        L = 2*3**lam; gap = 3**lam
        Dmax = sum(L - u[(2*tp-2)*2**delta+1] for tp in range(1, t))
        Dmin = sum(L - u[2*tp*2**delta] for tp in range(1, t))
        q0 = Dmax + Dmin + gap - len(Bp)*L
        extras.append([q0] + [L if i in Bp else 0 for i in range(1, k+1)] + [0])
    return u, chain, extras, tests, beta_k1
def tau_from_bits(k, tests, x):
    tau = {}; idx = {(B, t): n for n, (B, Bp, d, t) in enumerate(tests)}
    def rec(B, levels):
        n = len(B)
        if n == 1: tau[B[0]] = levels[0]; return
        lo, hi = [], []
        for t in range(1, n//2+1):
            l1, l2 = levels[2*t-2], levels[2*t-1]
            if x[idx[(tuple(B), t)]]: lo.append(l2); hi.append(l1)
            else: lo.append(l1); hi.append(l2)
        if n % 2: hi.append(levels[-1])
        rec(B[:n//2], lo); rec(B[n//2:], hi)
    if k >= 1: rec(list(range(1, k+1)), list(range(1, k+1)))
    return tau
def ball(k, u, beta_k1, tau, sigma, eps):
    c = [F(2*k*3**k)] + [F(u[tau[i]]) for i in range(1, k+1)] + [F(beta_k1) + k + F(3, 2)]
    r = sum(c)
    s = [0] + [tau[i] for i in range(1, k+1)] + [k+1]
    inv = {s[i]: i for i in range(k+2)}
    cp = list(c)
    for j in range(k+2): cp[inv[j]] += eps*F(sigma[j+1]-sigma[j], 2)
    rp = r + sum(x-y for x, y in zip(cp, c)) + eps*sigma[0]
    return c, r, cp, rp
def check(k, subsets):
    u, chain, extras, tests, bk1 = build(k); P = chain + extras; n = len(P); m = len(extras)
    assert m == m_of(k) and n == k+3+m and len({tuple(p) for p in P}) == n
    eps = F(1, 2*k+6); cnt = 0; mm = None; seen = set()
    for T in subsets(n):
        sigma = [1 if T >> j & 1 else -1 for j in range(k+3)]
        x = [T >> (k+3+i) & 1 for i in range(m)]
        tau = tau_from_bits(k, tests, x); assert sorted(tau.values()) == list(range(1, k+1))
        c, r, cp, rp = ball(k, u, bk1, tau, sigma, eps); assert rp > 0
        for j, p in enumerate(P):
            dist = sum(abs(ci - pi) for ci, pi in zip(cp, p))
            assert dist != rp and (dist <= rp) == bool(T >> j & 1), (k, T, j)
            g_ = abs(dist - rp); mm = g_ if mm is None else min(mm, g_)
        cnt += 1; seen.add(T)
    return n, m, cnt, len(seen), mm
if __name__ == '__main__':
    ap = argparse.ArgumentParser(description='Implementation from the text of the paper: exact check of every (or of random) subsets.')
    ap.add_argument('mode', choices=['all', 'sample']); ap.add_argument('k', type=int); ap.add_argument('N', type=int, nargs='?')
    ap.add_argument('--seed', type=int, default=20261129, help='the sample for k uses the seed S + k (default S = 20261129)')
    args = ap.parse_args()
    if (args.mode == 'sample') != (args.N is not None): ap.error('give N with "sample" and only with "sample"')
    mode = args.mode; k = args.k; t0 = time.time()
    if mode == 'all': n, m, cnt, ds, mm = check(k, lambda n: range(1 << n))
    else:
        N = args.N; rnd = random.Random(args.seed + k)
        n, m, cnt, ds, mm = check(k, lambda n: (rnd.getrandbits(n) for _ in range(N)))
    print(f'from-text k={k} d={k+2} n={n} m={m}: {cnt} subsets ({ds} distinct; {"ALL 2^n" if mode=="all" else "random"}) realised by closed l1-balls, exact Fractions; min |dist-r| = {mm}; {time.time()-t0:.1f}s', flush=True)
