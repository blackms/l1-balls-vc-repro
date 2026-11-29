# The fixed-radius corollary.
# Statement checked: the k + 2 + m(k) points P \ {p_0} of the main theorem are shattered by l1-balls of ONE radius
#   r = 2k*3^k + sum_{j=1..k} 3^j + beta_{k+1} + k + 3/2   (the common radius of Lemma 1),
# namely by the balls B[c', r] with c' = c^{tau_x} + eps * sum_j ((sigma_{j+1}-sigma_j)/2) e_{i_j},
# sigma_0 := -sigma_{k+2}, eps = 1/(2k+6).
# Every ball is checked from the definition (exact integers after scaling by 2(2k+6)): for every point p of
# P \ {p_0}:  ||c' - p||_1 < r  if p is in the target subset,  > r otherwise; the margin is recorded.
# Exhaustive for k = 1..KEX (all subsets of P \ {p_0}); random subsets for the k in SAMPLE (seeded).
# usage: fixed_radius_exhaustive.py [KEX [SAMPLE [NS]]] [--seed S]
#        KEX default 5; SAMPLE = comma-separated list of k (default none); NS random subsets per k (default 2000); seed default 20261129
import sys, os, itertools, random, argparse
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, 'theorem'))
from fractions import Fraction as F
from l1build import build, tau_of_bits, perturbed, l1s

ap = argparse.ArgumentParser(description='Fixed-radius corollary: exhaustive for k = 1..KEX, sampled for the k in SAMPLE.')
ap.add_argument('kex', type=int, nargs='?', default=5); ap.add_argument('sample', nargs='?', default='', help='comma-separated k, e.g. 8,16,32')
ap.add_argument('ns', type=int, nargs='?', default=2000); ap.add_argument('--seed', type=int, default=20261129, help='seed of the random subsets (default 20261129)')
ARGS = ap.parse_args()
if ARGS.sample and not all(v.isdigit() for v in ARGS.sample.split(',')): ap.error('SAMPLE must be a comma-separated list of integers')
KEX = ARGS.kex
SAMPLE = [int(v) for v in ARGS.sample.split(',')] if ARGS.sample else []
NS = ARGS.ns
SEED = ARGS.seed


def check(S, x, sig_rest, radii):
    """sig_rest = (sigma_1..sigma_{k+2}); returns (min margin chain, min margin extras), asserts correctness."""
    k = S['k']
    sig = [-sig_rest[-1]] + list(sig_rest)
    tau = tau_of_bits(S, x)
    c, rp, r, SC = perturbed(S, tau, sig)
    assert rp == r, 'radius changed'                       # r' = r exactly
    radii.add(F(rp, SC))
    mc = None
    for j in range(1, k + 3):
        dd = l1s(c, S['chain'][j], SC) - r
        assert (dd < 0) == (sig[j] == 1) and dd != 0
        mc = abs(dd) if mc is None else min(mc, abs(dd))
    me = None
    for bit, T in zip(x, S['tests']):
        dd = l1s(c, T['q'], SC) - r
        assert (dd < 0) == (bit == 1) and dd != 0
        me = abs(dd) if me is None else min(me, abs(dd))
    return mc, me, SC


for k in range(1, KEX + 1):
    S = build(k); mk = len(S['tests']); n = k + 2 + mk
    radii = set(); mc = me = None; cnt = 0; seen = set()
    for x in itertools.product((0, 1), repeat=mk):
        for sr in itertools.product((1, -1), repeat=k + 2):
            a, b, SC = check(S, x, sr, radii)
            mc = a if mc is None else min(mc, a)
            if b is not None: me = b if me is None else min(me, b)
            seen.add((x, sr)); cnt += 1
    assert cnt == 2 ** n == len(seen) and len(radii) == 1
    r = next(iter(radii))
    rform = F(2 * k * 3 ** k) + sum(3 ** j for j in range(1, k + 1)) + S['beta'][k + 1] + k + F(3, 2)
    assert r == rform
    print(f'k={k} d={k+2}: n = k+2+m(k) = {n} points (P without p_0); ALL 2^{n} = {cnt} subsets realised by balls of the '
          f'single radius r = {r}; min margin: chain {F(mc, SC)}, extras {F(me, SC) if me is not None else "-"}')

rng = random.Random(SEED)
for k in SAMPLE:
    S = build(k); mk = len(S['tests']); n = k + 2 + mk
    radii = set(); mc = me = None
    for _ in range(NS):
        x = tuple(rng.randrange(2) for _ in range(mk))
        sr = tuple(rng.choice((1, -1)) for _ in range(k + 2))
        a, b, SC = check(S, x, sr, radii)
        mc = a if mc is None else min(mc, a)
        if b is not None: me = b if me is None else min(me, b)
    # also the two trivial subsets and the alternating chain patterns
    for x in (tuple([0] * mk), tuple([1] * mk)):
        for sr in (tuple([1] * (k + 2)), tuple([-1] * (k + 2)), tuple((-1) ** j for j in range(k + 2))):
            check(S, x, sr, radii)
    assert len(radii) == 1
    print(f'k={k} d={k+2}: n = {n} points; {NS} random subsets (seed {SEED}) + 6 special ones, all realised by balls of '
          f'the single radius r = {next(iter(radii))}; min margin: chain {F(mc, SC)}, extras {F(me, SC)}')
print('OK')
