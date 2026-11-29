# Product lower bounds with exact certificates:  VC(5) >= 9  from the 8-point set in R^4 (general balls) x one point on a new axis (V_0(1) = 1).
# usage: product_cert.py vc_d4_n8_gen_s0.jsonl out_cert.jsonl [out_init.json]
#   (out_init.json, optional: the 9 points plus a tenth one, a starting configuration for the 10-point search)
import sys, json, time, numpy as np
if len(sys.argv) not in (3, 4): sys.exit("usage: product_cert.py vc_d4_n8_gen_s0.jsonl out_cert.jsonl [out_init.json]")
from fractions import Fraction as F
from vclib import *
o = [json.loads(l) for l in open(sys.argv[1]) if '"final"' in l][0]
P4 = [[int(v) for v in r] for r in o["P"]]; cert4 = {int(k): [F(s) for s in v] for k, v in o["cert"].items()}
n4 = len(P4)
# block-1 balls (c, rho) for every subset of the 8 points; depth of the origin t = rho - ||c||
balls = {}
for m in range(1 << n4):
    if m == 0: c = [F(1000)] * 4; rho = F(1, 2)
    elif m == (1 << n4) - 1: c = [F(0)] * 4; rho = F(1000)
    else:
        c = cert4[m]; ok, rho = realises(P4, m, c, "gen"); assert ok
    balls[m] = (c, rho, rho - sum(abs(x) for x in c))
tmax = max(abs(b[2]) for b in balls.values())
Lz = int(4 * tmax) + 10                                  # the extra point is Lz * e_5
P5 = [p + [0] for p in P4] + [[0, 0, 0, 0, Lz]]
cert = {}
for m in range(1 << (n4 + 1)):
    m1 = m & ((1 << n4) - 1); want = m >> n4 & 1
    c, rho, t = balls[m1]
    # block 2 (one axis): centre z, radius |z| + t must contain Lz iff want.  |Lz - z| <= |z| + t  <=>  z >= (Lz - t)/2  (0 <= z <= Lz)
    z = (F(Lz) - t) / 2 + (F(1) if want else F(-1))
    assert 0 < z < Lz
    cert[m] = c + [z]
    R = rho + abs(z)                                     # = ||c|| + |z| + t
    for i, p in enumerate(P5):
        dist = sum(abs(F(a) - b) for a, b in zip(p, cert[m]))
        assert (dist < R) == bool(m >> i & 1) and dist != R, (m, i)
print("VC(l1_5) >= 9 : product certificate verified exactly for all", 1 << (n4 + 1), "subsets; extra point", Lz, "* e_5")
json.dump({"final": True, "d": 5, "n": 9, "mode": "gen", "t_param": 0, "P": P5, "cert": {str(m): [str(x) for x in c] for m, c in cert.items()}}, open(sys.argv[2], "w"))
if len(sys.argv) == 4: json.dump({"P": P5 + [[37, -41, 29, -33, Lz // 2]]}, open(sys.argv[3], "w"))
