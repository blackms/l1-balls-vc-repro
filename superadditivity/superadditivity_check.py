"""Exact checks (Fractions, direct l1 distances, every subset) of instances of the superadditivity statements.
 T1  VC(d1+d2+1) >= VC(d1)+VC(d2): points (p,0,0), (0,q,Z); centre (c1,c2,s), s=(Z+r2+|c1|-r1-|c2|)/2, r=r1+|c2|+s.
       (a) own 6-point set of R^3 x itself -> 12 points of R^7 (4096 subsets)
       (b) own 6-point set of R^3 x a 3-point set of R^2 -> 9 points of R^6 (512 subsets)
 T2  V_t(d1+d2) >= V_t(d1)+V_t(d2): centre (c1,c2), radius |c1|+|c2|+t.
       (a) stored 7 points of R^4, t=7, x itself -> 14 points of R^8 (16384 subsets)
       (b) stored 5 points of R^3, t=0, x itself -> 10 points of R^6 (1024 subsets)
 T3  lifting VC(d) <= V_0^st(d+1): own 6 points of R^3 -> (p,Z) in R^4, balls of depth 0 (radius = |centre|), strict.
 T4  VC(d1+d2) >= VC(d1)+V_0^st(d2): own 6 points of R^3 (free radius) x stored 5 points of R^3 (depth 0, strict margin)
       scaled by lambda -> 11 points of R^6 (2048 subsets).
 Inputs: data/small_d/own_d3_n6_seed1.json ("own 6-point set"), data/small_d/vc_d4_n7_ptp_s0.jsonl, data/small_d/vc_d3_n5_pt0.jsonl.
 usage: superadditivity_check.py      (no arguments)"""
import sys, os, json, itertools
if len(sys.argv) != 1: sys.exit('usage: superadditivity_check.py      (no arguments)')
from fractions import Fraction as F
A = os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, 'data', 'small_d') + os.sep; O = A
def n1(v): return sum(abs(x) for x in v)
def dist(a, b): return sum(abs(x-y) for x, y in zip(a, b))
def check(P, c, r, mask):
    """exact: ball B[c,r] cuts out exactly `mask` of P, r > 0; returns min |dist - r|"""
    assert r > 0; mm = None
    for i, p in enumerate(P):
        dd = dist(p, c); inside = dd <= r
        assert inside == bool(mask >> i & 1), (mask, i)
        g = abs(dd-r); mm = g if mm is None else min(mm, g)
    return mm
def own_cert(fn):
    d = json.load(open(fn)); P = [tuple(F(v) for v in p) for p in d['P']]
    C = {int(k): ([F(x) for x in c], F(r)) for k, (c, r) in d['cert'].items()}
    for mk, (c, r) in C.items(): check(P, c, r, mk)
    return P, C
def stored_cert(fn):
    rec = None
    for line in open(fn):
        try: o = json.loads(line)
        except Exception: continue
        if o.get('cert'): rec = o
    P = [tuple(F(v) for v in p) for p in rec['P']]; t = F(rec.get('t_param', 0)); assert rec['mode'] in ('ptp', 'pt0')
    C = {int(k): [F(x) for x in v] for k, v in rec['cert'].items()}
    mg = min(check(P, c, n1(c)+t, mk) for mk, c in C.items()); assert len(C) == 2**len(P)
    return P, C, t, mg
def small_R2():
    P = [(F(0), F(0)), (F(6), F(1)), (F(2), F(5))]; C = {}
    grid = [F(x, 2) for x in range(-40, 41)]
    for c in itertools.product(grid, grid):
        ds = sorted((dist(p, c), i) for i, p in enumerate(P)); acc = 0
        for t in range(3):
            acc |= 1 << ds[t][1]; nxt = ds[t+1][0] if t < 2 else ds[t][0]+2
            if nxt > ds[t][0] and acc not in C: C[acc] = (list(c), (ds[t][0]+nxt)/2)
    C[0] = ([F(100), F(100)], F(1)); assert len(C) == 8
    for mk, (c, r) in C.items(): check(P, c, r, mk)
    return P, C
def T1(P1, C1, P2, C2, name):
    d1 = len(P1[0]); d2 = len(P2[0]); n_1 = len(P1); n_2 = len(P2)
    Z = max(abs(r2+n1(c1)-r1-n1(c2)) for c1, r1 in C1.values() for c2, r2 in C2.values()); Z = F(int(Z)+1)
    P = [tuple(p)+(F(0),)*d2+(F(0),) for p in P1] + [(F(0),)*d1+tuple(q)+(Z,) for q in P2]
    assert len(set(P)) == n_1+n_2; mm = None
    for m1, (c1, r1) in C1.items():
        for m2, (c2, r2) in C2.items():
            s = (Z+r2+n1(c1)-r1-n1(c2))/2; assert 0 <= s <= Z
            g = check(P, list(c1)+list(c2)+[s], r1+n1(c2)+s, m1 | (m2 << n_1)); mm = g if mm is None else min(mm, g)
    print(f'T1 {name}: {n_1}+{n_2} = {len(P)} points of R^{d1+d2+1} (Z = {Z}): all {2**(n_1+n_2)} subsets realised by closed l1-balls, exact; min |dist-r| = {float(mm):.4g}', flush=True)
def T2(P1, C1, t, name):
    d1 = len(P1[0]); n = len(P1)
    P = [tuple(p)+(F(0),)*d1 for p in P1] + [(F(0),)*d1+tuple(q) for q in P1]; assert len(set(P)) == 2*n; mm = None
    for m1, c1 in C1.items():
        for m2, c2 in C1.items():
            c = list(c1)+list(c2); g = check(P, c, n1(c)+t, m1 | (m2 << n)); mm = g if mm is None else min(mm, g)
    print(f'T2 {name}: {2*n} points of R^{2*d1}, depth t = {t}: all {4**n} subsets realised by balls B[c, |c|_1 + t], exact; min |dist-r| = {mm}', flush=True)
P6, C6 = own_cert(A+'own_d3_n6_seed1.json'); P3, C3 = small_R2()
print('3-point set of R^2:', [[int(v) for v in p] for p in P3], '- 8/8 subsets, exact')
T1(P6, C6, P6, C6, '(a) own 6-point set of R^3 x itself'); T1(P6, C6, P3, C3, '(b) own 6-point set of R^3 x 3 points of R^2')
P7, C7, t7, mg7 = stored_cert(O+'vc_d4_n7_ptp_s0.jsonl'); T2(P7, C7, t7, "(a) stored 7 points of R^4 x itself")
P5, C5, t5, mg5 = stored_cert(O+'vc_d3_n5_pt0.jsonl'); assert t5 == 0; T2(P5, C5, t5, "(b) stored 5 points of R^3 x itself")
# T3: lifting, depth 0
Z = F(int(max(abs(r-n1(c)) for c, r in C6.values()))+1); PL = [tuple(p)+(Z,) for p in P6]; mm = None
for mk, (c, r) in C6.items():
    s = (r-n1(c)+Z)/2; assert 0 < s < Z
    cc = list(c)+[s]; g = check(PL, cc, n1(cc), mk); assert g > 0; mm = g if mm is None else min(mm, g)
print(f'T3 lifting: 6 points (p, Z={Z}) of R^4: all 64 subsets realised by depth-0 balls B[c, |c|_1], strict; min |dist-r| = {float(mm):.4g}')
# T4: free-radius block x strict depth-0 block
tmax = max(abs(r-n1(c)) for c, r in C6.values()); lam = F(int(tmax/mg5)+2); assert tmax/lam < mg5
P = [tuple(p)+(F(0),)*3 for p in P6] + [(F(0),)*3+tuple(lam*v for v in q) for q in P5]; assert len(set(P)) == 11; mm = None
for m1, (c1, r1) in C6.items():
    for m2, c2 in C5.items():
        c2s = [lam*v for v in c2]; g = check(P, list(c1)+c2s, r1+n1(c2s), m1 | (m2 << 6)); mm = g if mm is None else min(mm, g)
print(f'T4 product: 6 (free radius, R^3) + 5 (depth 0, strict margin {mg5}, scaled by lambda = {lam}) = 11 points of R^6: all 2048 subsets realised, exact; min |dist-r| = {float(mm):.4g}')
