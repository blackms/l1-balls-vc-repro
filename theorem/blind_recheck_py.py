"""Independent pure-Python-int re-check (no numpy) of the balls built in blind_full_exact.py:
k<=6 all subsets, k=7,8 a random sample.  Guards against int64/dtype mistakes.
usage: blind_recheck_py.py [--seed S] [K:N ...]      N = all or a number of random balls; default 4:all 5:all 6:all 7:60000 8:60000;
       the sample for k is drawn with the seed S + k (default S = 1000)"""
import sys, itertools, random, argparse
from fractions import Fraction as F
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from load_P import load_P
from blind_structure import sphere

def rep_for(P, k, want=None):
    d = k+2; chain = P[:d+1]; ext = P[d+1:]; rep = {}
    for tau in itertools.permutations(range(1, k+1)):
        step = (0,)+tau+(k+1,); c, r = sphere(chain, step)
        bits = tuple(1 if sum(abs(c[i]-q[i]) for i in range(d)) < r else 0 for q in ext)
        rep.setdefault(bits, (step, c, r))
        if len(rep) == 2**len(ext): break
    return rep

def ball(step, c, r, s, d, eps=F(1, 2)):
    cc = list(c); cos = [None]*d; ds = F(0)
    for i, j in enumerate(step): cos[j] = i
    for j in range(d):
        dc = eps*(s[j+1]-s[j])/2; cc[cos[j]] += dc; ds += dc
    return cc, r+ds+eps*s[0]

def main(k, N, seed=1000):
    P = load_P(k); d = k+2; n = len(P); m = n-d-1; rep = rep_for(P, k); rnd = random.Random(seed+k); cnt = 0; seen = set()
    it = (itertools.product(itertools.product((0, 1), repeat=m), itertools.product((1, -1), repeat=d+1)) if N is None else
          ((tuple(rnd.randint(0, 1) for _ in range(m)), tuple(rnd.choice((1, -1)) for _ in range(d+1))) for _ in range(N)))
    for bits, s in it:
        step, c, r = rep[bits]; cc, rr = ball(step, c, r, s, d)
        tgt = [v > 0 for v in s]+[bool(b) for b in bits]
        assert rr > 0
        for p, tg in zip(P, tgt):
            dist = sum(abs(ci-pi) for ci, pi in zip(cc, p))
            assert dist != rr and (dist < rr) == tg
        seen.add((bits, s)); cnt += 1
    print(f'pure-python recheck k={k}: {cnt} balls ({len(seen)} distinct subsets{" = ALL" if N is None else ", random"}) OK', flush=True)

if __name__ == '__main__':
    ap = argparse.ArgumentParser(description='Pure-Python-integer re-check of the balls of blind_full_exact.py.')
    ap.add_argument('--seed', type=int, default=1000, help='the sample for k uses the seed S + k (default S = 1000)')
    ap.add_argument('runs', nargs='*', default=['4:all', '5:all', '6:all', '7:60000', '8:60000'], metavar='K:N')
    args = ap.parse_args()
    for spec in args.runs:
        kk, _, nn = spec.partition(':')
        if not kk.isdigit() or not (nn == 'all' or nn.isdigit()): ap.error('each run is K:N with N = all or a number, e.g. 6:all 8:60000')
        main(int(kk), None if nn == 'all' else int(nn), args.seed)
