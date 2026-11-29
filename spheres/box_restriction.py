# The box restriction.  For d+1 points of R^d with pairwise distinct coordinates in every direction, a box
# K in {0..d+1}^d (K_i = number of points with p[i] < c_i) with some K_i in {0, d+1} has column i of the gradient
# matrix G = (sigma, -1) equal to -/+ the last column, so G is singular: no transversal sphere there.
# Check with a third exact counter (Fractions only; it imports nothing) over ALL (d+2)^d boxes on the stored configurations
# (field P of the last record of the files given as arguments): counts, and number of non-singular boxes with K_i in {0,d+1}.
# usage: box_restriction.py data/spheres/sph_dD_*.jsonl [...]      (d = 6 and 7 together: about half a minute)
import sys, os, json, itertools
if len(sys.argv) < 2 or not all(os.path.isfile(a) for a in sys.argv[1:]): sys.exit('usage: box_restriction.py FILE.jsonl [...]      (files of data/spheres/)')
from fractions import Fraction as F


def solve(G, rhs):
    n = len(G); M = [[F(v) for v in row] + [F(b)] for row, b in zip(G, rhs)]
    for col in range(n):
        piv = next((r for r in range(col, n) if M[r][col] != 0), None)
        if piv is None: return None
        M[col], M[piv] = M[piv], M[col]; pv = M[col][col]; M[col] = [v / pv for v in M[col]]
        for r in range(n):
            if r != col and M[r][col] != 0:
                f = M[r][col]; M[r] = [a - f * b for a, b in zip(M[r], M[col])]
    return [M[i][n] for i in range(n)]


def count(P):
    d = len(P[0]); n = d + 1
    assert len(P) == n and all(len({p[i] for p in P}) == n for i in range(d))
    srt = [sorted(p[i] for p in P) for i in range(d)]
    rank = [[srt[i].index(p[i]) for i in range(d)] for p in P]
    spheres = 0; nonsing = 0; nonsing_outer = 0; radii = set()
    for K in itertools.product(range(n + 1), repeat=d):
        rows = [tuple(1 if rank[j][i] < K[i] else -1 for i in range(d)) for j in range(n)]
        if len(set(rows)) < n: continue                                        # two equal rows: singular
        G = [list(r) + [-1] for r in rows]
        sol = solve(G, [sum(G[j][i] * P[j][i] for i in range(d)) for j in range(n)])
        if sol is None: continue
        nonsing += 1
        outer = any(k in (0, n) for k in K)
        if outer: nonsing_outer += 1
        c, r = sol[:d], sol[d]
        if r > 0 and all((K[i] == 0 or c[i] > srt[i][K[i] - 1]) and (K[i] == n or c[i] < srt[i][K[i]]) for i in range(d)):
            assert all(sum(abs(a - b) for a, b in zip(c, p)) == r for p in P)
            assert not outer
            spheres += 1; radii.add(r)
    return spheres, nonsing, nonsing_outer, len(radii)


for fn in sys.argv[1:]:
    rec = None
    for line in open(fn, encoding='utf8'):
        line = line.strip()
        if line.startswith('{'):
            o = json.loads(line)
            if o.get('final'): rec = o
    P = [tuple(F(v) for v in p) for p in rec['P']]; d = len(P[0])
    s, ns, nso, nr = count(P)
    print(f"{fn.split('/')[-1]}: d={d}: all {(d+2)**d} boxes: {s} transversal circumscribed spheres ({nr} distinct radii); "
          f"non-singular boxes {ns}, of which with some K_i in {{0, d+1}}: {nso}; file says exact = {rec.get('exact')}")
print('OK')
