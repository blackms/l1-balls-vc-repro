"""Second exact check (Fractions) of the small-d certificates; shares no code with verify_cert.py.
File format: jsonl, last record with 'cert' = {mask: centre}; mode 'gen' (free radius) or 'ptp'/'pt0' (radius = ||c||_1 + t).
usage: own_verify_smalld.py file.jsonl [...]"""
import sys, json
from fractions import Fraction as F
if len(sys.argv) < 2 or not all(__import__('os').path.isfile(a) for a in sys.argv[1:]): sys.exit('usage: own_verify_smalld.py file.jsonl [...]')
for fn in sys.argv[1:]:
    rec = None
    with open(fn) as f:
        for line in f:
            line = line.strip()
            if not line.startswith('{'): continue
            try: o = json.loads(line)
            except Exception: continue
            if o.get('cert'): rec = o
    P = [tuple(F(v) for v in p) for p in rec['P']]; n = len(P); d = len(P[0]); mode = rec['mode']; t = F(rec.get('t_param', 0))
    assert len(set(P)) == n and all(len(p) == d for p in P)
    cert = {int(k): [F(x) for x in v] for k, v in rec['cert'].items()}
    ok = 0; mm = None; trivial = 0
    for mask in range(2**n):
        if mode == 'gen' and mask in (0, 2**n-1) and mask not in cert:
            trivial += 1; ok += 1; continue          # empty set / full set: always realisable (tiny far ball / huge ball)
        c = cert[mask]; assert len(c) == d
        dist = [sum(abs(a-b) for a, b in zip(c, p)) for p in P]
        ins = [dist[i] for i in range(n) if mask >> i & 1]; outs = [dist[i] for i in range(n) if not mask >> i & 1]
        if mode == 'gen':
            lo = max(ins) if ins else F(0); hi = min(outs) if outs else lo+2
            assert lo < hi; r = (lo+hi)/2
        else:
            r = sum(abs(x) for x in c) + t
        assert r > 0 and all(x < r for x in ins) and all(x > r for x in outs)
        g = min(abs(x-r) for x in dist); mm = g if mm is None else min(mm, g); ok += 1
    print(f'{fn.split("/")[-1]}: d={d} n={n} mode={mode} t={t}: {ok}/{2**n} subsets exact OK ({trivial} trivial), min margin {mm}; P={[[int(v) for v in p] for p in P]}')
