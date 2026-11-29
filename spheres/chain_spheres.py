# Transversal circumscribed l1-spheres of a coordinatewise chain of d+1 points of R^d -- exact enumeration.
# Definitions: (c, r) circumscribed: ||c - p_j||_1 = r for all j; transversal: no c_i equals a
# coordinate p_j[i], and the d+1 gradients (sigma^j, -1) are linearly independent.
# METHOD A (independent of the lemma): for EVERY box K in {0..d+1}^d (K_i = number of points with p_j[i] < c_i),
#   build G = rows (sigma^j, -1); if det G != 0 solve G (c, r) = (sigma^j . p_j) exactly (Fractions) and accept iff
#   c lies strictly inside the box and r > 0.  Also counted: boxes with det G != 0 at all, by type.
# METHOD B (the lemma): bijections s: coordinates -> steps {0..d-1}; centre from the triangular system; accept iff
#   strictly inside the box.  Also the forced coordinates of steps 0 and d-1.
# Claims tested: A == B on every chain; every sphere of A sits in a bijection box (in particular no K_i in {0, d+1});
#   count <= (d-2)!; = (d-2)! for the chain of the main theorem ("chain of the theorem", "jitter31" in the output) and
#   for its small perturbations.
# usage: chain_spheres.py [D:N,D:N,...] [--seed S]
#        D:N = N random chains per kind in dimension D with METHOD A (default 3:40,4:24,5:8); seed default 20261129
import sys, os, itertools, random, math, argparse
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, 'theorem'))
from fractions import Fraction as F
from l1build import build

ap = argparse.ArgumentParser(description='Circumscribed l1-spheres of chains: all boxes (method A) against the bijection count (method B).')
ap.add_argument('full', nargs='?', default='3:40,4:24,5:8', help='D:N,... random chains per kind with method A')
ap.add_argument('--seed', type=int, default=20261129, help='seed of the random chains (default 20261129)')
ARGS = ap.parse_args()
if not all(len(a.split(':')) == 2 and all(v.isdigit() for v in a.split(':')) for a in ARGS.full.split(',')): ap.error('give D:N,D:N,...')
SEED = ARGS.seed
rng = random.Random(SEED)


def solve(G, rhs):
    """Exact Gaussian elimination; returns solution or None if singular."""
    n = len(G)
    M = [[F(v) for v in row] + [F(b)] for row, b in zip(G, rhs)]
    for col in range(n):
        piv = next((r for r in range(col, n) if M[r][col] != 0), None)
        if piv is None:
            return None
        M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        M[col] = [v / pv for v in M[col]]
        for r in range(n):
            if r != col and M[r][col] != 0:
                f = M[r][col]
                M[r] = [a - f * b for a, b in zip(M[r], M[col])]
    return [M[i][n] for i in range(n)]


def method_A(P):
    d = len(P[0]); n = d + 1
    assert len(P) == n
    found = []; nonsing = 0; nonsing_outer = 0
    for K in itertools.product(range(n + 1), repeat=d):      # K_i in 0..d+1
        G = [[1 if j < K[i] else -1 for i in range(d)] + [-1] for j in range(n)]
        rhs = [sum(G[j][i] * P[j][i] for i in range(d)) for j in range(n)]
        sol = solve(G, rhs)
        if sol is None:
            continue
        nonsing += 1
        if any(k in (0, n) for k in K): nonsing_outer += 1
        c, r = sol[:d], sol[d]
        ok = r > 0
        for i in range(d):
            lo = P[K[i] - 1][i] if K[i] >= 1 else None
            hi = P[K[i]][i] if K[i] <= n - 1 else None
            if (lo is not None and not c[i] > lo) or (hi is not None and not c[i] < hi): ok = False
        if ok:
            assert all(sum(abs(ci - pi) for ci, pi in zip(c, p)) == r for p in P)     # from the definition
            found.append((K, tuple(c), r))
    return found, nonsing, nonsing_outer


def method_B(P):
    d = len(P[0])
    D = [[P[j + 1][i] - P[j][i] for i in range(d)] for j in range(d)]          # steps 0..d-1
    cnt = 0; boxes = []
    for s in itertools.permutations(range(d)):                                 # s[i] = step of coordinate i
        ok = True; c = [None] * d
        for j in range(d):
            i_j = s.index(j)
            below = sum(D[j][i] for i in range(d) if s[i] < j)
            above = sum(D[j][i] for i in range(d) if s[i] > j)
            cj2 = P[j][i_j] + P[j + 1][i_j] + below - above                     # = 2 c_{i_j}
            if not (2 * P[j][i_j] < cj2 < 2 * P[j + 1][i_j]): ok = False; break
            c[i_j] = F(cj2, 2)
        if ok:
            cnt += 1; boxes.append(tuple(s[i] + 1 for i in range(d)))
    dom0 = [i for i in range(d) if 2 * D[0][i] > sum(D[0])]
    domL = [i for i in range(d) if 2 * D[d - 1][i] > sum(D[d - 1])]
    return cnt, sorted(boxes), dom0, domL


def chain_from_steps(steps):
    d = len(steps[0]); P = [tuple([F(0)] * d)]
    for st in steps:
        P.append(tuple(a + b for a, b in zip(P[-1], st)))
    return P


def random_chain(d, kind):
    if kind == 'uniform':
        return chain_from_steps([[F(rng.randint(1, 30)) for _ in range(d)] for _ in range(d)])
    if kind == 'dominant':                       # step 0 dominated by coord 0, last step by coord d-1, middle free
        st = [[F(rng.randint(1, 30)) for _ in range(d)] for _ in range(d)]
        st[0][0] = sum(st[0][1:]) + rng.randint(1, 40)
        st[d - 1][d - 1] = sum(st[d - 1][:-1]) + rng.randint(1, 40)
        return chain_from_steps(st)
    if kind == 'jitter31':                       # the chain of the theorem with every coordinate moved by a random rational in [-1/25, 1/25]
        base = build(d - 2)['chain']
        return [tuple(F(v) + F(rng.randint(-40, 40), 1000) for v in p) for p in base]
    raise ValueError


def is_chain(P):
    return all(P[j + 1][i] > P[j][i] for j in range(len(P) - 1) for i in range(len(P[0])))


full = {int(a.split(':')[0]): int(a.split(':')[1]) for a in ARGS.full.split(',')}      # random chains per kind with METHOD A (all boxes)
for d in sorted(full):
    fac = math.factorial(d - 2)
    # the chain of the theorem
    P = [tuple(F(v) for v in p) for p in build(d - 2)['chain']]
    fa, ns, nso = method_A(P); cb, boxes, d0, dl = method_B(P)
    assert len(fa) == cb == fac and sorted(K for K, c, r in fa) == boxes and nso == 0 and ns == math.factorial(d)
    assert len({r for K, c, r in fa}) == 1
    print(f'd={d}: chain of the theorem (k={d-2}): all {(d+2)**d} boxes: {len(fa)} transversal circumscribed spheres = (d-2)! = {fac}, one radius '
          f'{fa[0][2]}; non-singular boxes {ns} = d!, none with some K_i in {{0, d+1}}; forced coordinates of steps 0, d-1: {d0}, {dl}')
    for kind in ('uniform', 'dominant', 'jitter31'):
        hist = {}; mx = 0
        for _ in range(full[d]):
            P = random_chain(d, kind)
            assert is_chain(P)
            fa, ns, nso = method_A(P); cb, boxes, d0, dl = method_B(P)
            assert len(fa) == cb, (kind, P)
            assert sorted(K for K, c, r in fa) == boxes
            assert ns == math.factorial(d) and nso == 0
            assert cb <= fac
            if cb > 0: assert len(d0) == 1 and len(dl) == 1 and d0 != dl
            if kind == 'jitter31': assert cb == fac
            hist[cb] = hist.get(cb, 0) + 1; mx = max(mx, cb)
        print(f'   {kind:9s}: {full[d]} random chains, all {(d+2)**d} boxes each (exact): counts {dict(sorted(hist.items()))}; max {mx} <= (d-2)! = {fac}; '
              f'method A = method B on every chain; every sphere in a "one coordinate per step" box')

# METHOD B alone on many random chains (fast), d = 3..7
for d in range(3, 8):
    fac = math.factorial(d - 2); N = {3: 20000, 4: 20000, 5: 8000, 6: 1500, 7: 250}[d]
    for kind in ('uniform', 'dominant'):
        hist = {}
        for _ in range(N):
            P = random_chain(d, kind)
            cb, boxes, d0, dl = method_B(P)
            assert cb <= fac
            if cb > 0: assert len(d0) == 1 and len(dl) == 1 and d0 != dl
            hist[cb] = hist.get(cb, 0) + 1
        print(f'd={d} method B, {N} random chains ({kind}): counts {dict(sorted(hist.items()))}; max {max(hist)} <= (d-2)! = {fac} <= d! = {math.factorial(d)}')
print('seed', SEED, 'OK')
