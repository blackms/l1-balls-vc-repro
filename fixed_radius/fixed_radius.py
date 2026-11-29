# The fixed-radius corollary, third program: P \ {p0} shattered by l1-balls of ONE radius r (choose sigma_0 := -sigma_{k+2}
# in the perturbation of the sphere): exhaustive exact check for k = 1..K (d = 3..K+2), on the functions of theorem/from_text.py.
# usage: fixed_radius.py K
import sys, os; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, 'theorem'))
from fractions import Fraction as F
import from_text as o
if len(sys.argv) != 2 or not sys.argv[1].isdigit(): sys.exit('usage: fixed_radius.py K      (checks k = 1..K, i.e. d = 3..K+2; K = 5 in the reference run)')
for k in range(1, int(sys.argv[1])+1):
    u, chain, extras, tests, bk1 = o.build(k); P = chain[1:] + extras; n = len(P); m = len(extras); eps = F(1, 2*k+6); radii = set(); mm = None
    for T in range(1 << n):
        sig = [1 if T >> j & 1 else -1 for j in range(k+2)]; sigma = [-sig[-1]] + sig
        x = [T >> (k+2+i) & 1 for i in range(m)]
        tau = o.tau_from_bits(k, tests, x); c, r, cp, rp = o.ball(k, u, bk1, tau, sigma, eps); radii.add(rp)
        for j, p in enumerate(P):
            dist = sum(abs(a-b) for a, b in zip(cp, p)); assert dist != rp and (dist <= rp) == bool(T >> j & 1)
            g = abs(dist-rp); mm = g if mm is None else min(mm, g)
    assert len(radii) == 1
    print(f'k={k} d={k+2}: {n} = d + m(d-2) points, all {1<<n} subsets by balls of the single radius {radii.pop()}; min margin {mm}', flush=True)
