#!/usr/bin/env python3
"""Write every point set of data/points/, every certificate of data/certificates/ and the sphere lists of
data/spheres/spheres_d*.list.txt from the programs and input files of the package.

usage: export_sets.py OUTDIR      (writes OUTDIR/points, OUTDIR/certificates, OUTDIR/spheres; `make data-check` compares
                                   them byte by byte with data/)

Point files: NAME.txt (one point per line, coordinates separated by blanks; read by verify_standalone.py) and NAME.json
({"d", "n", "points"}).  Certificate files: NAME.cert.txt, one ball per subset, "MASK c_1 ... c_d r".
  printed_d{D}_n{N}       printed parametrisation, D = 3..10; built by the four programs that construct it
                          (theorem/own_construction.py, from_text.py, milp_lib.py, l1build.py), which must agree point by
                          point; certificates for D = 3..7
  alt_d{D}_n{N}           alternative parametrisation, D = 6..10 (field P of data/alt_parametrisation/lift_k*.json);
                          certificates for D = 6, 7
  small_*                 the small-dimension sets (data/small_d/, data/source_tables/), each with its certificate
  superadd_*              the point sets of the superadditivity instances, each with its certificate
  spheres_d{D}_n{D+1}     the configurations with 1, 4, 12, 30, 96, 306 circumscribed spheres (D = 2..7), each with the
                          list of its spheres (OUTDIR/spheres/spheres_d{D}.list.txt, checked by spheres/check_sphere_list.py)
This program only writes points and balls; the certificates are decided by verify_standalone.py.
"""
import contextlib, glob, io, json, os, re, sys
from fractions import Fraction as F
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, os.pardir)
sys.dont_write_bytecode = True
for sub in ('theorem', 'superadditivity', 'spheres'): sys.path.insert(0, os.path.join(ROOT, sub))
sys.path.insert(0, HERE)
if len(sys.argv) != 2: sys.exit(__doc__)
OUT = sys.argv[1]
for sub in ('points', 'certificates', 'spheres'): os.makedirs(os.path.join(OUT, sub), exist_ok=True)
import make_certificate as mc
import own_construction, from_text, milp_lib, l1build
from load_P import load_P


def n1(v): return sum(abs(F(x)) for x in v)


def num(v):
    v = F(v); return int(v) if v.denominator == 1 else str(v)


def write_points(name, P, note):
    d = len(P[0]); n = len(P); base = os.path.join(OUT, 'points', name)
    mc.write_points(base + '.txt', P)
    with open(base + '.json', 'w') as f:
        json.dump({'d': d, 'n': n, 'points': [[num(v) for v in p] for p in P]}, f); f.write('\n')
    print('%s: %d points in R^%d%s' % (name, n, d, note))


def write_cert(name, balls, d):
    """balls: iterable of (mask, centre, radius)"""
    with open(os.path.join(OUT, 'certificates', name + '.cert.txt'), 'w') as f:
        f.write('# %s: one ball per subset; line = MASK c_1 ... c_%d r\n' % (name, d))
        for mask, c, r in balls: f.write(mc.fmt(mask, c, r))


# ------------------------------------------------------------------ the two parametrisations
for k in range(1, 9):
    A = [tuple(p) for p in own_construction.build(k)['P']]
    u, chain, extras, tests, bk1 = from_text.build(k); B = [tuple(p) for p in chain + extras]
    ch, ex, _ = milp_lib.build_points(k); C = [tuple(p) for p in ch + ex]
    S = l1build.build(k); D = [tuple(p) for p in S['chain']] + [tuple(T['q']) for T in S['tests']]
    assert A == B == C == D, 'the constructions of the printed parametrisation disagree at k=%d' % k
    name = 'printed_d%d_n%d' % (k + 2, len(A))
    write_points(name, A, ', k=%d, max |coordinate| %d' % (k, max(abs(v) for p in A for v in p)))
    if k <= 5: mc.printed(k, os.path.join(OUT, 'certificates', name + '.cert.txt'))
print('printed parametrisation, k = 1..8: the four programs build identical point sets')
for k in range(4, 9):
    P = load_P(k); name = 'alt_d%d_n%d' % (k + 2, len(P))
    write_points(name, P, ', k=%d, max |coordinate| %d' % (k, max(abs(v) for p in P for v in p)))
    if k <= 5: mc.alt(k, os.path.join(OUT, 'certificates', name + '.cert.txt'))

# ------------------------------------------------------------------ small dimensions
SD = os.path.join(ROOT, 'data', 'small_d')
for name, src in (('small_d3_n6_first', 'vc_d3_n6_gen_s0.jsonl'), ('small_d4_n8', 'vc_d4_n8_gen_s0.jsonl'), ('small_d5_n9', 'vc_d5_n9_product.jsonl'),
                  ('small_d4_n7_depth7', 'vc_d4_n7_ptp_s0.jsonl'), ('small_d3_n5_depth0', 'vc_d3_n5_pt0.jsonl')):
    tmp = os.path.join(OUT, 'points', name + '.tmp')
    mc.from_jsonl(os.path.join(SD, src), os.path.join(OUT, 'certificates', name + '.cert.txt'), tmp)
    P = [[F(x) for x in ln.split()] for ln in open(tmp)]; os.remove(tmp)
    write_points(name, P, ' (from data/small_d/%s)' % src)
tmp = os.path.join(OUT, 'points', 'x.tmp')
mc.from_json(os.path.join(SD, 'own_d3_n6_seed1.json'), os.path.join(OUT, 'certificates', 'small_d3_n6_second.cert.txt'), tmp)
P = [[F(x) for x in ln.split()] for ln in open(tmp)]; os.remove(tmp)
write_points('small_d3_n6_second', P, ' (from data/small_d/own_d3_n6_seed1.json)')

# the five-point table of arXiv:2611.13337 with radius |centre|_1, plus the origin
tex = open(os.path.join(ROOT, 'data', 'source_tables', 'tables_2611.13337.txt'), encoding='utf8').read()


def vec(s): return tuple(F(v.strip().replace('\\', '').replace(' ', '')) for v in s.split(','))


end = tex.index('\\label{table shattering scaling radius}'); blk = tex[tex.rindex('\\begin{table}', 0, end):end]
pts0 = {int(m.group(1)): vec(m.group(2)) for m in re.finditer(r'x_(\d)\s*&=\s*\(([^)]*)\)', blk)}
cent0 = {}
for m in re.finditer(r'\$(\\emptyset|\\\{[0-9,]*\\\})\$\s*&\s*\$\(([^)]*)\)\$', blk):
    cent0[frozenset() if 'emptyset' in m.group(1) else frozenset(int(v) for v in re.findall(r'\d', m.group(1)))] = vec(m.group(2))
assert sorted(pts0) == [1, 2, 3, 4, 5] and len(cent0) == 32
six = [(F(0),) * 3] + [pts0[i] for i in range(1, 6)]
C6T = {}                                            # mask over (origin, x1..x5) -> (centre, radius)
for I, c in cent0.items():
    for with0 in (0, 1): C6T[with0 | sum(1 << i for i in I)] = (c, n1(c) + (F(1, 2) if with0 else -F(1, 2)))
write_points('small_d3_n6_table_plus_origin', six, ' (origin + the five points of the table of arXiv:2611.13337)')
write_cert('small_d3_n6_table_plus_origin', ((mk, c, r) for mk, (c, r) in sorted(C6T.items())), 3)
S5T = [pts0[i] for i in range(1, 6)]; C5T = {sum(1 << (i - 1) for i in I): c for I, c in cent0.items()}

# ------------------------------------------------------------------ superadditivity instances
argv = sys.argv; sys.argv = argv[:1]
with contextlib.redirect_stdout(io.StringIO()):
    import superadditivity_check as sc                # runs its checks; its data are reused below
sys.argv = argv
Z0 = lambda k: (F(0),) * k


def t1(P1, C1, P2, C2, Z):                           # points (p, 0, 0), (0, q, Z); centre (c1, c2, s)
    d1 = len(P1[0]); d2 = len(P2[0]); k1 = len(P1)
    P = [tuple(p) + Z0(d2) + (F(0),) for p in P1] + [Z0(d1) + tuple(q) + (Z,) for q in P2]
    balls = []
    for m1, (c1, r1) in sorted(C1.items()):
        for m2, (c2, r2) in sorted(C2.items()):
            s = (Z + r2 + n1(c1) - r1 - n1(c2)) / 2
            balls.append((m1 | (m2 << k1), list(c1) + list(c2) + [s], r1 + n1(c2) + s))
    return P, balls


def t2(P1, C1, t):                                   # fixed depth t: centre (c1, c2), radius |c|_1 + t
    d1 = len(P1[0]); k1 = len(P1)
    P = [tuple(p) + Z0(d1) for p in P1] + [Z0(d1) + tuple(q) for q in P1]
    return P, [(m1 | (m2 << k1), list(c1) + list(c2), n1(list(c1) + list(c2)) + t) for m1, c1 in sorted(C1.items()) for m2, c2 in sorted(C1.items())]


def t4(P1, C1, P2, C2, lam):                         # free-radius block x strict depth-0 block scaled by lam
    d1 = len(P1[0]); d2 = len(P2[0]); k1 = len(P1)
    P = [tuple(p) + Z0(d2) for p in P1] + [Z0(d1) + tuple(lam * v for v in q) for q in P2]
    balls = []
    for m1, (c1, r1) in sorted(C1.items()):
        for m2, c2 in sorted(C2.items()):
            c2s = [lam * v for v in c2]; balls.append((m1 | (m2 << k1), list(c1) + c2s, r1 + n1(c2s)))
    return P, balls


def zmax(C1, C2): return F(int(max(abs(r2 + n1(c1) - r1 - n1(c2)) for c1, r1 in C1.values() for c2, r2 in C2.values())) + 1)


lam = F(int(max(abs(r - n1(c)) for c, r in sc.C6.values()) / sc.mg5) + 2)
INST = [('superadd_d7_n12', t1(sc.P6, sc.C6, sc.P6, sc.C6, zmax(sc.C6, sc.C6)), 'second 6-point set of R^3 with itself, one more coordinate'),
        ('superadd_d6_n9', t1(sc.P6, sc.C6, sc.P3, sc.C3, zmax(sc.C6, sc.C3)), 'second 6-point set of R^3 with 3 points of R^2, one more coordinate'),
        ('superadd_d8_n14_depth7', t2(sc.P7, sc.C7, sc.t7), '7 points of R^4 at depth 7, with themselves'),
        ('superadd_d6_n10_depth0', t2(sc.P5, sc.C5, sc.t5), '5 points of R^3 at depth 0, with themselves'),
        ('superadd_d6_n11', t4(sc.P6, sc.C6, sc.P5, sc.C5, lam), 'second 6-point set (free radius) with 5 points at depth 0 scaled by %s' % lam),
        ('superadd_d7_n12_table', t1(six, C6T, six, C6T, max(max(abs(r2 + n1(c1) - r1 - n1(c2)) for c1, r1 in C6T.values() for c2, r2 in C6T.values()), F(1))),
         'table plus origin, with itself, one more coordinate'),
        ('superadd_d6_n11_table', t4(six, C6T, S5T, C5T, F(1)), 'table plus origin (free radius) with the table at depth 0')]
for name, (P, balls), note in INST:
    assert len(set(P)) == len(P) and len(balls) == 2 ** len(P)
    write_points(name, P, ' (%s)' % note); write_cert(name, balls, len(P[0]))

# ------------------------------------------------------------------ sphere configurations
import own_sphere_count
best = {}
for fn in sorted(glob.glob(os.path.join(ROOT, 'data', 'spheres', 'sph_d*.jsonl'))):
    for line in open(fn):
        try: o = json.loads(line)
        except ValueError: continue
        if o.get('final') and o.get('exact') is not None and o['exact'] > best.get(o['d'], (0, None, None))[0]:
            best[o['d']] = (o['exact'], o['P'], os.path.basename(fn))
for d in sorted(best):
    cl, P, fn = best[d]; cnt, sph = own_sphere_count.count(P)
    write_points('spheres_d%d_n%d' % (d, d + 1), P, ' (from data/spheres/%s): %d circumscribed spheres listed' % (fn, cnt))
    with open(os.path.join(OUT, 'spheres', 'spheres_d%d.list.txt' % d), 'w') as f:
        f.write('# the %d transversal circumscribed l1-spheres of data/points/spheres_d%d_n%d.txt; line = c_1 ... c_%d r\n' % (cnt, d, d + 1, d))
        for K, x in sorted(sph, key=lambda s: s[0]): f.write(' '.join(str(v) for v in x) + '\n')
