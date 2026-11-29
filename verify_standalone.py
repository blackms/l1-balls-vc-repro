#!/usr/bin/env python3
"""Check a shattering certificate from the definition.  Standard library only; exact rational arithmetic.

usage: verify_standalone.py POINTS.txt CERTIFICATE.txt
  POINTS       one point per line: d rationals separated by blanks ("7", "-3/2"); text after "#" is ignored
  CERTIFICATE  one ball per line: MASK c_1 ... c_d r   (centre c, radius r > 0; bit i of MASK is set if and only if
               point i, counted from 0, is claimed to lie in the closed l1-ball B[c, r] = {x : sum_j |x_j - c_j| <= r})
The points are shattered by closed l1-balls iff every one of the 2^n subsets is cut out by some ball; this program
recomputes every distance and compares it with r.  Exit status 0 iff all 2^n subsets are certified."""
import sys
from fractions import Fraction as F


def rows(name):
    with (sys.stdin if name == "-" else open(name)) as f:
        for line in f:
            row = line.split("#")[0].split()
            if row: yield row


if len(sys.argv) != 3: sys.exit(__doc__)
P = [[F(x) for x in row] for row in rows(sys.argv[1])]
n, d = len(P), len(P[0])
if any(len(p) != d for p in P) or len({tuple(p) for p in P}) != n: sys.exit("POINTS: rows of different length, or a repeated point")
seen, balls, gap = bytearray(2 ** n), 0, None
for row in rows(sys.argv[2]):
    if len(row) != d + 2: sys.exit("CERTIFICATE: a line must be MASK, %d centre coordinates, radius" % d)
    mask, c, r = int(row[0]), [F(x) for x in row[1:d + 1]], F(row[d + 1])
    if not (r > 0 and 0 <= mask < 2 ** n): sys.exit("CERTIFICATE: radius must be positive and 0 <= MASK < 2^n")
    dist = [sum(abs(x - y) for x, y in zip(p, c)) for p in P]
    inside = sum(1 << i for i in range(n) if dist[i] <= r)            # the definition of the closed ball
    if inside != mask: sys.exit("FAIL: the ball given for subset %d contains exactly the subset %d" % (mask, inside))
    g = min(abs(x - r) for x in dist); gap = g if gap is None else min(gap, g)
    seen[mask] = 1; balls += 1
done = sum(seen)
print("%d points in R^%d; %d balls checked; subsets certified: %d of %d; min |distance - r| = %s%s"
      % (n, d, balls, done, 2 ** n, gap, " (no point on a sphere: the open balls cut out the same subsets)" if gap else ""))
print("SHATTERED: every subset is cut out by a closed l1-ball" if done == 2 ** n else "NOT CERTIFIED: %d subsets have no ball in this file" % (2 ** n - done))
sys.exit(0 if done == 2 ** n else 1)
