# construction-agnostic MILP + exact check of the small-d sets (the points are typed in here, not read from the certificates)
# usage: milp_smalld.py      (no arguments)
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, "theorem"))
from milp_lib import ShatterMILP, exact_check
if len(sys.argv) != 1: sys.exit("usage: milp_smalld.py      (no arguments)")
sets = {
 "d3 first": [(20,-8,0),(-14,16,-4),(21,-21,-12),(-5,-10,-30),(-21,-4,12),(-11,-12,28)],
 "d3 second": [(-12,1,-12),(-4,-7,-2),(-12,-5,-4),(-9,10,-9),(3,4,7),(5,6,4)],
 "d4 n8": [(-2,-14,-13,-12),(-29,11,20,-9),(22,18,7,5),(5,13,-1,27),(-20,26,5,21),(-25,-8,4,-19),(-9,25,21,18),(-8,-6,-28,-5)],
}
sets["d5 n9"] = [p + (0,) for p in sets["d4 n8"]] + [(0,0,0,0,16008)]
for name, P in sets.items():
    S = ShatterMILP(P); n = len(P); ok = 0; bad = []; minh = None
    for mask in range(1 << n):
        st, c, r = S.solve(mask, 1e-3)
        if st != "feasible": bad.append((mask, st)); continue
        h = exact_check(P, mask, c, denom=10**8)[0]
        if h <= 0: bad.append((mask, "exact")); continue
        ok += 1; minh = h if minh is None else min(minh, h)
    print(f"{name}: {ok}/{1<<n} subsets exact-verified; bad {bad}; min half-gap found {float(minh):.4f}", flush=True)
