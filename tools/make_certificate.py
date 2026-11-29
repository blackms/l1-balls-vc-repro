#!/usr/bin/env python3
"""Write explicit shattering certificates in the format read by verify_standalone.py: one ball per subset,
"MASK c_1 ... c_d r" with exact rationals (bit i of MASK set <=> point i lies in the closed ball).

usage: make_certificate.py printed K CERT.txt         printed parametrisation, k = K: the ball of the construction for
                                                      every subset (theorem/own_construction.py: tau_from_bits, centre,
                                                      ball with eps = 1/(2k+6)); points: data/points/printed_d{K+2}_n*.txt
       make_certificate.py alt K CERT.txt             alternative parametrisation, k = K (4..8): for every stored sphere of
                                                      data/alt_parametrisation/lift_kK.json and every sign vector s the
                                                      ball (c, r) - eps * G^{-1} s, G = the sign matrix of the d + 1 points
                                                      on the sphere; points: data/points/alt_d{K+2}_n*.txt
       make_certificate.py jsonl FILE.jsonl CERT.txt POINTS.txt
                                                      a stored certificate {mask: centre} (data/small_d/*.jsonl,
                                                      data/alt_parametrisation/vc_*.jsonl): the radius is the midpoint
                                                      between the largest distance inside and the smallest outside
                                                      (free radius), or |c|_1 + t (fixed depth t); if the empty or the
                                                      full subset has no stored centre, a small far ball / a large ball
       make_certificate.py json FILE.json CERT.txt POINTS.txt
                                                      a stored certificate {mask: [centre, radius]} (data/small_d/own_*.json)
CERT.txt may be "-" (standard output), e.g. to check a large certificate without storing it:
       python3 tools/make_certificate.py printed 6 - | python3 verify_standalone.py data/points/printed_d8_n16.txt -
This program only writes balls; whether they are right is decided by verify_standalone.py, which shares no code with it.
"""
import itertools, json, os, sys
from fractions import Fraction as F
HERE = os.path.dirname(os.path.abspath(__file__))
sys.dont_write_bytecode = True


def fmt(mask, c, r):
    return '%d %s %s\n' % (mask, ' '.join(str(F(x)) for x in c), str(F(r)))


def dist(a, b):
    return sum(abs(F(x) - F(y)) for x, y in zip(a, b))


def open_out(fn):
    return sys.stdout if fn == '-' else open(fn, 'w')


def write_points(fn, P):
    with open(fn, 'w') as f:
        for p in P: f.write(' '.join(str(F(v)) for v in p) + '\n')


def printed(k, cert):
    sys.path.insert(0, os.path.join(HERE, os.pardir, 'theorem'))
    import own_construction as oc
    S = oc.build(k); d = k + 2; m = len(S['ext']); eps = F(1, 2 * k + 6)
    f = open_out(cert)
    f.write('# printed parametrisation, k=%d: %d points of R^%d, one ball per subset; line = MASK c_1 ... c_%d r\n' % (k, len(S['P']), d, d))
    for xi, x in enumerate(itertools.product((0, 1), repeat=m)):
        step = oc.tau_from_bits(k, x); c, r = oc.centre(S, step)
        xmask = sum(b << (d + 1 + i) for i, b in enumerate(x))
        for s in itertools.product((1, -1), repeat=d + 1):
            cc, rr = oc.ball(S, step, c, r, s, eps)
            f.write(fmt(sum(1 << j for j in range(d + 1) if s[j] > 0) | xmask, cc, rr))
    if f is not sys.stdout: f.close()


def inverse(M):
    n = len(M); W = [[F(x) for x in r] + [F(int(i == j)) for j in range(n)] for i, r in enumerate(M)]
    for c in range(n):
        p = next(i for i in range(c, n) if W[i][c] != 0); W[c], W[p] = W[p], W[c]
        iv = 1 / W[c][c]; W[c] = [x * iv for x in W[c]]
        for i in range(n):
            if i != c and W[i][c] != 0: f = W[i][c]; W[i] = [x - f * y for x, y in zip(W[i], W[c])]
    return [r[n:] for r in W]


def alt(k, cert):
    J = json.load(open(os.path.join(HERE, os.pardir, 'data', 'alt_parametrisation', 'lift_k%d.json' % k)))
    P = J['P']; n = len(P); d = len(P[0]); f = open_out(cert)
    f.write('# alternative parametrisation, k=%d: %d points of R^%d, one ball per subset; line = MASK c_1 ... c_%d r\n' % (k, n, d, d))
    for E in J['entries']:
        c = [F(x) for x in E['centre']]; r = F(E['radius']); eps = F(E['eps'])
        B = [i for i in range(n) if dist(c, P[i]) == r]
        if len(B) != d + 1: sys.exit('lift_k%d.json: a stored sphere does not pass through exactly d + 1 points' % k)
        G = [[1 if c[j] > P[i][j] else -1 for j in range(d)] + [-1] for i in B]
        Ginv = inverse(G)
        for s in itertools.product((1, -1), repeat=d + 1):
            x = [c[a] - eps * sum(Ginv[a][b] * s[b] for b in range(d + 1)) for a in range(d)]
            rr = r - eps * sum(Ginv[d][b] * s[b] for b in range(d + 1))
            f.write(fmt(sum(1 << i for i in range(n) if dist(x, P[i]) <= rr), x, rr))
    if f is not sys.stdout: f.close()


def last_record(fn):
    rec = None
    for line in open(fn):
        line = line.strip()
        if not line.startswith('{'): continue
        try: o = json.loads(line)
        except ValueError: continue
        if o.get('cert'): rec = o
    if rec is None: sys.exit('%s: no record with a certificate' % fn)
    return rec


def from_jsonl(src, cert, points):
    rec = last_record(src); P = [[F(v) for v in p] for p in rec['P']]; n = len(P); d = len(P[0])
    mode = rec['mode']; t = F(rec.get('t_param', 0)); C = {int(a): [F(x) for x in v] for a, v in rec['cert'].items()}
    write_points(points, P); f = open_out(cert)
    f.write('# from %s (mode %s, t = %s): line = MASK c_1 ... c_%d r\n' % (os.path.basename(src), mode, t, d))
    for mask in range(2 ** n):
        ins = [i for i in range(n) if mask >> i & 1]; outs = [i for i in range(n) if not mask >> i & 1]
        if mode == 'gen':
            if mask in C:
                c = C[mask]
                lo = max(dist(c, P[i]) for i in ins) if ins else F(0)
                hi = min(dist(c, P[i]) for i in outs) if outs else lo + 2
                r = (lo + hi) / 2
            elif not ins: c = [max(p[j] for p in P) + 1 for j in range(d)]; r = F(1, 2)
            elif not outs: c = P[0]; r = max(dist(c, p) for p in P) + 1
            else: sys.exit('%s: no centre for mask %d' % (src, mask))
        else:
            if mask not in C: sys.exit('%s: no centre for mask %d' % (src, mask))
            c = C[mask]; r = sum(abs(x) for x in c) + t
        f.write(fmt(mask, c, r))
    if f is not sys.stdout: f.close()


def from_json(src, cert, points):
    J = json.load(open(src)); P = J['P']; write_points(points, P); f = open_out(cert)
    f.write('# from %s: line = MASK c_1 ... c_%d r\n' % (os.path.basename(src), len(P[0])))
    for mask in range(2 ** len(P)):
        c, r = J['cert'][str(mask)]; f.write(fmt(mask, [F(x) for x in c], F(r)))
    if f is not sys.stdout: f.close()


if __name__ == '__main__':
    a = sys.argv[1:]
    if len(a) == 3 and a[0] == 'printed' and a[1].isdigit() and int(a[1]) >= 1: printed(int(a[1]), a[2])
    elif len(a) == 3 and a[0] == 'alt' and a[1].isdigit() and 4 <= int(a[1]) <= 8: alt(int(a[1]), a[2])
    elif len(a) == 4 and a[0] == 'jsonl': from_jsonl(a[1], a[2], a[3])
    elif len(a) == 4 and a[0] == 'json': from_json(a[1], a[2], a[3])
    else: sys.exit(__doc__)
