# Table of arXiv:2611.13337 (5 points of R^3, balls with the origin on the sphere): exact check of its 32 centres, then
# self-tests of the search library (finder, MILP, completion) on that set.  usage: test_vc.py      (no arguments)
import sys, numpy as np, time
if len(sys.argv) != 1: sys.exit("usage: test_vc.py      (no arguments)")
from fractions import Fraction as F
from vclib import *
# paper, Table "scaling radius": 5 points in R^3, radius r(p) = ||p||_1
X = [(24,32,-47),(37,27,6),(31,-8,-41),(2,-12,-12),(-24,15,-11)]
tab = {(): (-2,0,0), (1,2,3,4,5): (98,98,-102), (1,): (0,13,-39), (2,3,4,5): (98,15,-12), (2,): (27,13,98), (1,3,4,5): (5,98,-102),
 (3,): (31,-2,-8), (1,2,4,5): (19,17,-18), (4,): (2,-102,-16), (1,2,3,5): (99,99,F(-21,2)), (5,): (-102,14,0), (1,2,3,4): (98,-102,-102),
 (1,2): (24,98,-3), (3,4,5): (-102,-12,-42), (1,3): (-2,6,-102), (2,4,5): (9,28,-13), (1,4): (2,13,-37), (2,3,5): (99,15,F(-21,2)),
 (1,5): (-2,98,-37), (2,3,4): (37,-3,-14), (2,3): (36,-8,-2), (1,4,5): (2,98,-20), (2,4): (23,13,-14), (1,3,5): (-2,13,-102),
 (2,5): (F(39,2),16,F(-21,2)), (1,3,4): (18,-14,-102), (3,4): (25,-102,-17), (1,2,5): (F(19,2),99,F(-21,2)), (3,5): (-17,0,-43), (1,2,4): (23,13,-16),
 (4,5): (-26,-14,-13), (1,2,3): (99,99,F(-19,2))}
bad = []
for I, c in tab.items():
    m = sum(1 << (i - 1) for i in I); ok, r = realises(X, m, c, ("pt", 0))
    if not ok: bad.append(I)
print("paper table (pointed, t=0): patterns", len(tab), "failing exact check:", bad)
t0 = time.time(); f = Finder(X, ("pt", 0)); print("finder pointed:", f.run(), "/", f.target(), round(time.time() - t0, 2), "s")
t0 = time.time(); f = Finder(X, "gen"); print("finder gen:", f.run(), "/", f.target(), round(time.time() - t0, 2), "s")
c, dl, st = milp_pattern(X, 0b00101, ("pt", 0)); print("milp pointed {1,3}:", c, dl, st)
c, dl, st = milp_pattern(X, 0b00101, "gen"); print("milp gen {1,3}:", c, dl, st)
for mode in (("pt", 0), "gen"):
    t0 = time.time(); f = Finder(X, mode); print("finder2", mode, f.run(), "/", f.target(), round(time.time() - t0, 2), "s")
    t0 = time.time(); cert, bad = complete(np.array(X), mode); print("complete", mode, len(cert), bad, verify_certificate(X, cert, mode), round(time.time() - t0, 2), "s")
