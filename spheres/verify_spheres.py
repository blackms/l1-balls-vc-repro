# Fractions re-verification of the best sphere counts: every counted box solution is re-solved with fractions and checked directly.
# usage: verify_spheres.py      (no arguments; reads data/spheres/sph_d*.jsonl)
import sys, os, json, glob
from sphlib import *
if len(sys.argv) != 1: sys.exit("usage: verify_spheres.py      (no arguments)")
best = {}
for fn in sorted(glob.glob(os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, "data", "spheres", "sph_d*.jsonl"))):
    for line in open(fn):
        try: o = json.loads(line)
        except Exception: continue
        if o.get("final") and o.get("exact") is not None and o["exact"] > best.get(o["d"], (0, None))[0]: best[o["d"]] = (o["exact"], o["P"])
for d in sorted(best):
    cnt, P = best[d]; c, boxes, ns = exact_count(P, want_boxes=True)
    ok = sum(1 for K in boxes.tolist() if box_solution(P, K)[1])
    radii = {box_solution(P, K)[0][1] for K in boxes.tolist()[:50]}
    print("d=%d  exact count=%d  fractions-verified=%d  nonsingular boxes=%d of %d  (d-2)!=%d  d^d=%d" % (d, c, ok, (d + 2) ** d - ns, (d + 2) ** d, __import__('math').factorial(d - 2), d ** d))
    print("     P =", P)
