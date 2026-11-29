"""Exact re-check of a certificate file {'P': [...], 'cert': {mask: ([c...], r)}} (centre and radius per subset) with Fractions.
usage: recheck_cert.py cert.json"""
import sys, json
if len(sys.argv) != 2: sys.exit('usage: recheck_cert.py cert.json')
from fractions import Fraction as F
d = json.load(open(sys.argv[1])); P = d['P']; n = len(P); ok = 0; mmin = None
for mask in range(2**n):
    c, r = d['cert'][str(mask)]; c = [F(x) for x in c]; r = F(r); assert r > 0
    for a, p in enumerate(P):
        dd = sum(abs(ci-pi) for ci, pi in zip(c, p))
        assert dd != r and (dd < r) == bool(mask >> a & 1)
        mmin = abs(dd-r) if mmin is None else min(mmin, abs(dd-r))
    ok += 1
print(f'{sys.argv[1].split("/")[-1]}: n={n} d={len(P[0])} points {P}: {ok}/{2**n} subsets exact OK, min margin {float(mmin):.4g}')
