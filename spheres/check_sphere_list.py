#!/usr/bin/env python3
"""Check a list of circumscribed l1-spheres from the definition.  Standard library only; exact rational arithmetic.

usage: check_sphere_list.py POINTS.txt SPHERES.txt
  POINTS   d + 1 points of R^d, one per line (as for verify_standalone.py)
  SPHERES  one sphere per line: c_1 ... c_d r
For every line: r > 0; all d + 1 distances sum_j |p_j - c_j| equal r (circumscribed); no c_j equals a coordinate of a
point and the d + 1 vectors (sign(c - p), -1) are linearly independent (transversal).  The spheres must be pairwise
distinct.  This shows that the points have AT LEAST as many transversal circumscribed spheres as the file has lines; that
there are no more is the result of the exhaustive counts (spheres/verify_spheres.py, own_sphere_count.py, box_restriction.py).
Exit status 0 iff every line passes."""
import sys
from fractions import Fraction as F


def rows(name):
    with open(name) as f:
        return [[F(x) for x in line.split('#')[0].split()] for line in f if line.split('#')[0].split()]


def det(M):
    M = [r[:] for r in M]; n = len(M); D = F(1)
    for c in range(n):
        p = next((i for i in range(c, n) if M[i][c] != 0), None)
        if p is None: return F(0)
        if p != c: M[c], M[p] = M[p], M[c]; D = -D
        D *= M[c][c]
        for i in range(c + 1, n):
            f = M[i][c] / M[c][c]; M[i] = [x - f * y for x, y in zip(M[i], M[c])]
    return D


if len(sys.argv) != 3: sys.exit(__doc__)
P = rows(sys.argv[1]); S = rows(sys.argv[2]); d = len(P[0])
if len(P) != d + 1 or any(len(p) != d for p in P): sys.exit('POINTS: need d + 1 points of R^d')
for n, s in enumerate(S, 1):
    if len(s) != d + 1: sys.exit('SPHERES: line %d must be c_1 ... c_%d r' % (n, d))
    c, r = s[:d], s[d]
    if not (r > 0 and all(sum(abs(x - y) for x, y in zip(p, c)) == r for p in P)): sys.exit('FAIL: line %d is not a circumscribed sphere' % n)
    if any(c[j] == p[j] for p in P for j in range(d)): sys.exit('FAIL: line %d: a centre coordinate equals a point coordinate' % n)
    if det([[1 if c[j] > p[j] else -1 for j in range(d)] + [-1] for p in P]) == 0: sys.exit('FAIL: line %d: gradients dependent' % n)
if len({tuple(s) for s in S}) != len(S): sys.exit('FAIL: repeated sphere')
print('%d points in R^%d: %d pairwise distinct transversal circumscribed l1-spheres verified; %d distinct radii' % (d + 1, d, len(S), len({s[d] for s in S})))
