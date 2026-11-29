"""Structure of the point sets, derived from the points alone (field P only).
For the first d+1 points (a chain, monotone in every coordinate) and a bijection
coordinate i <-> step j (c_i strictly between p_j[i] and p_{j+1}[i]) the equidistance
system is triangular:  2 c_i = p_j[i]+p_{j+1}[i] + sum_{i': step(i')<j} D_j[i'] - sum_{i': step(i')>j} D_j[i'].
We enumerate bijections, keep those whose centre is strictly inside its cell, and
evaluate the remaining points (exact Fractions).
usage: blind_structure.py [k ...]      (default 4 5 6 7 8; all (k+2)! bijections are enumerated for k <= 6)"""
import sys, itertools, collections
from fractions import Fraction as F
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from load_P import load_P

def sphere(chain, step_of_coord):
    d = len(chain[0])
    c = [None]*d
    for i in range(d):
        j = step_of_coord[i]
        s = chain[j][i] + chain[j+1][i]
        for i2 in range(d):
            if i2 == i: continue
            D = chain[j+1][i2] - chain[j][i2]
            if step_of_coord[i2] < j: s += D
            else: s -= D
        ci = F(s, 2)
        if not (chain[j][i] < ci < chain[j+1][i]): return None
        c[i] = ci
    r = sum(abs(c[i]-chain[0][i]) for i in range(d))
    for p in chain:
        assert sum(abs(c[i]-p[i]) for i in range(d)) == r
    return c, r

def main(k, all_bij=False):
    P = load_P(k); d = k+2; n = len(P)
    chain = P[:d+1]; ext = P[d+1:]
    for i in range(d):
        assert all(chain[j][i] < chain[j+1][i] for j in range(d)), 'chain not monotone'
    print(f'k={k} d={d} n={n} extras={len(ext)}')
    if all_bij:
        cnt = 0; kinds = collections.Counter()
        for perm in itertools.permutations(range(d)):
            if sphere(chain, perm) is not None:
                cnt += 1; kinds[(perm[0], perm[d-1])] += 1
        print('  valid bijections among all (k+2)!:', cnt, dict(kinds))
    pats = collections.defaultdict(list); minmarg = None; radii = set(); c0s=set(); cls=set()
    incell_fail = 0
    for tau in itertools.permutations(range(1, k+1)):
        step = (0,) + tau + (k+1,)
        res = sphere(chain, step)
        assert res is not None
        c, r = res
        radii.add(r); c0s.add(c[0]); cls.add(c[d-1])
        # strict position of c wrt the extras' coordinates too
        for q in ext:
            for i in range(d):
                if c[i] == q[i]: incell_fail += 1
        bits = []
        for q in ext:
            m = sum(abs(c[i]-q[i]) for i in range(d)) - r
            assert m != 0
            bits.append(1 if m < 0 else 0)
            if minmarg is None or abs(m) < minmarg: minmarg = abs(m)
        pats[tuple(bits)].append(tau)
    print('  #tau', sum(len(v) for v in pats.values()), 'distinct extras patterns', len(pats), 'of', 2**len(ext))
    print('  radii', radii, 'c0', c0s, 'c_last', cls, 'min |margin| extras', minmarg, 'c==q coordinate coincidences', incell_fail)
    tau = tuple(range(1,k+1)); c, r = sphere(chain, (0,)+tau+(k+1,))
    print('  centre for identity:', [str(x) for x in c], 'r', r)
    sizes = collections.Counter(len(v) for v in pats.values())
    print('  fibre sizes', sorted(sizes.items()))

if __name__ == '__main__':
    if not all(a.isdigit() for a in sys.argv[1:]): sys.exit('usage: blind_structure.py [k ...]      (default 4 5 6 7 8)')
    for k in [int(a) for a in sys.argv[1:]] or (4,5,6,7,8):
        main(k, all_bij=(k <= 6))
