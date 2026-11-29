# Small dimensions and superadditivity instances ("Prop. 6" in the output = the proposition on superadditivity).
# usage: small_d_checks.py [TABLES [CERTDIR]] [--seed S]
#   TABLES  = a text file with the two 5-point tables of arXiv:2611.13337 in TeX notation: either the TeX source of that
#             paper or the extract shipped here (default data/source_tables/tables_2611.13337.txt); read as text only
#   CERTDIR = directory with the small-d certificate files (default data/small_d);  --seed: seed of part (c), default 3
# (a) the paper's two 5-point tables of R^3: "radius r(p) = ||p||_1" (depth 0) and "fixed radius 20.5":
#     every subset checked exactly, margins as stated in the captions;
# (b) the depth-0 table plus the origin: 6 points of R^3, all 64 subsets, balls B[P_I, ||P_I|| +- 1/2];
# (c) the embedding l1_3 -> l_inf_4;
# (d) certificates: VC(4) >= 8, VC(5) >= 9, V_7(4) >= 7 (own checker);
# (e) Proposition 6 on printed data only: (b) 6 + 5 = 11 points of R^6, (c) lift of the 6 points to depth 0 in R^4,
#     (d) 6 + 6 = 12 points of R^7.
import sys, re, json, itertools, os, argparse
from fractions import Fraction as F

_D = os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, 'data')
ap = argparse.ArgumentParser(description='Small dimensions: the published tables, the six points, certificates, superadditivity instances.')
ap.add_argument('tables', nargs='?', default=os.path.join(_D, 'source_tables', 'tables_2611.13337.txt'))
ap.add_argument('certdir', nargs='?', default=os.path.join(_D, 'small_d'))
ap.add_argument('--seed', type=int, default=3, help='seed of the random vectors of part (c) (default 3)')
ARGS = ap.parse_args()
if not os.path.isfile(ARGS.tables) or not os.path.isdir(ARGS.certdir): ap.error('TABLES must be a file and CERTDIR a directory')
tex = open(ARGS.tables, encoding='utf8', errors='replace').read()
certdir = ARGS.certdir


def l1(a, b):
    return sum(abs(x - y) for x, y in zip(a, b))


def norm(a):
    return sum(abs(x) for x in a)


def vec(s):
    return tuple(F(v.strip().replace('\\', '').replace(' ', '')) for v in s.split(','))


def parse_table(label):
    end = tex.index('\\label{' + label + '}')
    start = tex.rindex('\\begin{table}', 0, end)
    blk = tex[start:end]
    pts = {}
    for m in re.finditer(r'x_(\d)\s*&=\s*\(([^)]*)\)', blk):
        pts[int(m.group(1))] = vec(m.group(2))
    cent = {}
    for m in re.finditer(r'\$(\\emptyset|\\\{[0-9,]*\\\})\$\s*&\s*\$\(([^)]*)\)\$', blk):
        key = m.group(1)
        I = frozenset() if 'emptyset' in key else frozenset(int(v) for v in re.findall(r'\d', key))
        assert I not in cent
        cent[I] = vec(m.group(2))
    return pts, cent


# ---------- (a) ----------
pts0, cent0 = parse_table('table shattering scaling radius')
ptsF, centF = parse_table('table shattering fixed radius R3')
for name, pts, cent in (('scaled radius r(p)=||p||_1', pts0, cent0), ('fixed radius 20.5', ptsF, centF)):
    assert sorted(pts) == [1, 2, 3, 4, 5] and len(cent) == 32, (name, len(pts), len(cent))
    print(name, ': points', {i: tuple(int(v) for v in p) for i, p in pts.items()})
ok = 0; mn = None
for I, c in cent0.items():
    r = norm(c)
    for i, x in pts0.items():
        dd = l1(x, c) - r
        assert (dd <= -1) if i in I else (dd >= 1), (I, i, dd)
        mn = abs(dd) if mn is None else min(mn, abs(dd))
    ok += 1
print(f'depth-0 table: {ok}/32 subsets, ||x_i - P_I|| <= ||P_I|| - 1 (i in I), >= ||P_I|| + 1 (i not in I); min |dist - ||P_I||| = {mn}; '
      f'min ||P_I|| = {min(norm(c) for c in cent0.values())}')
ok = 0; mi = None; mo = None
for I, c in centF.items():
    for i, x in ptsF.items():
        dd = l1(x, c)
        if i in I:
            assert dd <= 20; mi = dd if mi is None else max(mi, dd)
        else:
            assert dd >= 21; mo = dd if mo is None else min(mo, dd)
    ok += 1
print(f'fixed-radius table: {ok}/32 subsets with radius 20.5: max in-distance {mi}, min out-distance {mo}')

# ---------- (b) six points ----------
six = [tuple(F(0) for _ in range(3))] + [pts0[i] for i in range(1, 6)]
assert len(set(six)) == 6
cert6 = {}                                    # mask over (origin, x1..x5) -> (centre, radius)
mn = None
for I, c in cent0.items():
    for with0 in (0, 1):
        r = norm(c) + (F(1, 2) if with0 else -F(1, 2))
        assert r > 0
        mask = with0 | sum(1 << i for i in I)
        for j, p in enumerate(six):
            dd = l1(p, c) - r
            assert dd != 0 and ((dd < 0) == bool(mask >> j & 1)), (I, with0, j)
            mn = abs(dd) if mn is None else min(mn, abs(dd))
        cert6[mask] = (c, r)
assert len(cert6) == 64
print(f'six points = origin + the 5 points of the depth-0 table: 64/64 subsets by B[P_I, ||P_I|| +- 1/2]; min |dist - r| = {mn} '
      f'(strict: closed and open balls); radii in [{min(r for c, r in cert6.values())}, {max(r for c, r in cert6.values())}]')
# can the fixed-radius table take the origin as a sixth point with the centres of the table and a free radius?
bad = 0
for I, c in centF.items():
    din = max([l1(ptsF[i], c) for i in I], default=F(-1)); dout = min([l1(ptsF[i], c) for i in ptsF if i not in I], default=F(10 ** 9))
    if not (din < norm(c) < dout): bad += 1
print(f'fixed-radius table + origin with the table\'s centres and a free radius: {32 - bad}/32 centres separate the origin both ways '
      f'(not used; the six points come from the depth-0 table)')

# ---------- (c) embedding ----------
import random
rng = random.Random(ARGS.seed)
Tm = [(1, 1, 1), (1, 1, -1), (1, -1, 1), (-1, 1, 1)]
for _ in range(20000):
    x = [rng.randint(-50, 50) for _ in range(3)]
    assert max(abs(sum(a * b for a, b in zip(row, x))) for row in Tm) == sum(abs(v) for v in x)
print('embedding T: ||Tx||_inf = ||x||_1 on 20000 random integer vectors of R^3 (identity: max over sign vectors); '
      'bounds floor((3*2^(d-1)+1)/2) for d = 3..7:', [(3 * 2 ** (d - 1) + 1) // 2 for d in range(3, 8)])

# ---------- (d) certificates ----------
def load(fn):
    rec = None
    for line in open(os.path.join(certdir, fn), encoding='utf8'):
        line = line.strip()
        if line.startswith('{'):
            o = json.loads(line)
            if o.get('cert'): rec = o
    return rec


def verify(fn):
    rec = load(fn)
    P = [tuple(F(v) for v in row) for row in rec['P']]; n = len(P); d = len(P[0])
    assert len(set(P)) == n
    cert = {int(k): tuple(F(s) for s in v) for k, v in rec['cert'].items()}
    mode = rec['mode']; t = F(rec.get('t_param', 0)); mn = None; balls = {}
    for mask in range(1 << n):
        inn = [P[i] for i in range(n) if mask >> i & 1]; out = [P[i] for i in range(n) if not mask >> i & 1]
        if mode == 'ptp':
            c = cert[mask]; r = norm(c) + t
        elif not inn:
            c = tuple(max(p[j] for p in P) + 1 for j in range(d)); r = F(1, 2)
        elif not out:
            c = P[0]; r = max(l1(c, p) for p in P) + 1
        else:
            c = cert[mask]; r = (max(l1(c, p) for p in inn) + min(l1(c, p) for p in out)) / 2
        assert r > 0
        for p in inn:
            assert l1(c, p) < r
        for p in out:
            assert l1(c, p) > r
        mg = min(abs(l1(c, p) - r) for p in P); mn = mg if mn is None else min(mn, mg)
        balls[mask] = (c, r)
    print(f'{fn}: d={d} n={n} mode={mode} t={t}: {1 << n}/{1 << n} subsets, min |dist - r| = {mn}')
    return P, balls


P8, B8 = verify('vc_d4_n8_gen_s0.jsonl')
P9, B9 = verify('vc_d5_n9_product.jsonl')
P7, B7 = verify('vc_d4_n7_ptp_s0.jsonl')
P6p, B6p = verify('vc_d3_n6_gen_s0.jsonl')

# ---------- (e) Proposition 6 on printed data ----------
S1 = six; C1 = cert6                              # free radius, 6 points of R^3
S2 = [pts0[i] for i in range(1, 6)]               # depth 0, strict, margin >= 1
C2 = {sum(1 << (i - 1) for i in I): c for I, c in cent0.items()}
mu = min(abs(l1(q, c) - norm(c)) for c in C2.values() for q in S2)
tau = max(abs(r - norm(c)) for c, r in C1.values())
lam = F(1)
assert lam > tau / mu
pts = [p + (F(0),) * 3 for p in S1] + [(F(0),) * 3 + tuple(lam * v for v in q) for q in S2]
assert len(set(pts)) == 11
cnt = 0
for m1 in range(64):
    for m2 in range(32):
        c1, r1 = C1[m1]; c2 = C2[m2]
        c = c1 + tuple(lam * v for v in c2); r = r1 + lam * norm(c2)
        assert r > 0
        for j, p in enumerate(pts):
            want = (m1 >> j & 1) if j < 6 else (m2 >> (j - 6) & 1)
            dd = l1(p, c) - r
            assert dd != 0 and (dd < 0) == bool(want)
        cnt += 1
print(f'Prop. 6(b) instance: VC(3) + V_0^st(3): 11 points of R^6 (tau = {tau}, mu = {mu}, lambda = {lam}): {cnt}/2048 subsets, strict')
# (c) lifting
Z = max(abs(r - norm(c)) for c, r in C1.values()) + 1
lifted = [p + (Z,) for p in S1]
for mask, (c, r) in C1.items():
    s = (r - norm(c) + Z) / 2
    assert 0 < s < Z
    cc = c + (s,)
    for j, p in enumerate(lifted):
        dd = l1(p, cc) - norm(cc)
        assert dd != 0 and (dd < 0) == bool(mask >> j & 1)
print(f'Prop. 6(c) instance: the 6 points lifted to height Z = {Z} in R^4 are strictly shattered by depth-0 balls: 64/64')
# (d) 6 + 6 in R^7
Zs = max(abs(r2 + norm(c1) - r1 - norm(c2)) for c1, r1 in C1.values() for c2, r2 in C1.values())
Zs = max(Zs, F(1))
pts = [p + (F(0),) * 3 + (F(0),) for p in S1] + [(F(0),) * 3 + q + (Zs,) for q in S1]
assert len(set(pts)) == 12
cnt = 0
for m1 in range(64):
    c1, r1 = C1[m1]
    for m2 in range(64):
        c2, r2 = C1[m2]
        s = (Zs + r2 + norm(c1) - r1 - norm(c2)) / 2
        assert 0 <= s <= Zs
        c = c1 + c2 + (s,); r = r1 + norm(c2) + s
        for j, p in enumerate(pts):
            want = (m1 >> j & 1) if j < 6 else (m2 >> (j - 6) & 1)
            dd = l1(p, c) - r
            assert dd != 0 and (dd < 0) == bool(want)
        cnt += 1
print(f'Prop. 6(d) instance: VC(3) + VC(3) <= VC(7): 12 points of R^7 (Z = {Zs}): {cnt}/4096 subsets, strict')
# (a) with t = 7: 7 + 7 points of R^8
cnt = 0
pts = [p + (F(0),) * 4 for p in P7] + [(F(0),) * 4 + p for p in P7]
for m1 in range(128):
    c1, r1 = B7[m1]
    for m2 in range(128):
        c2, r2 = B7[m2]
        c = c1 + c2; r = norm(c) + 7
        for j, p in enumerate(pts):
            want = (m1 >> j & 1) if j < 7 else (m2 >> (j - 7) & 1)
            dd = l1(p, c) - r
            assert (dd <= 0) == bool(want)
        cnt += 1
print(f'Prop. 6(a) instance (t = 7): 14 points of R^8 by balls B[c, ||c|| + 7]: {cnt}/16384 subsets (closed balls)')
print('OK')
