# The main theorem ("Theorem 1" in the output) on the printed parametrisation, second exhaustive program (on l1build.py).
# (i) the k = 2 instance written out and compared with the values of the worked example of the paper;
# (ii) Lemma 1 (all k! permutations for k <= 6), Lemma 3/4 (all bit vectors) and Theorem 1 (every subset of P,
#      ball (c', r') of Lemma 2 with eps = 1/(2k+6), each point decided from the definition) for k = 1..KMAX.
# usage: second_exhaustive.py [KMAX]      (default 6; KMAX = 8, i.e. d = 3..10, takes about 4 minutes)
import sys, itertools
from fractions import Fraction as F
from l1build import build, tau_of_bits, centre2, perturbed, l1s, m_rec

if len(sys.argv) > 2 or not all(a.isdigit() and int(a) >= 1 for a in sys.argv[1:]):
    sys.exit('usage: second_exhaustive.py [KMAX]      (default 6; KMAX = 8, i.e. d = 3..10, takes about 4 minutes)')
KMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 6


def digit_sum_m(k):
    return sum(bin(i).count('1') for i in range(k))


# ---------- (i) k = 2 ----------
S = build(2)
print('k=2 chain :', S['chain'])
print('k=2 extras:', [T['q'] for T in S['tests']], ' tests:', [(T['B'], T['t'], T['lam'], T['L'], T['gap'], T['leak']) for T in S['tests']])
assert S['chain'] == [(0, 0, 0, 0), (77, 2, 2, 1), (115, 8, 8, 37), (117, 26, 26, 73), (118, 27, 27, 77)]
assert [T['q'] for T in S['tests']] == [(-3, 6, 0, 0)]
assert S['a'] == [77, 38, 2, 1] and S['b'] == [1, 36, 36, 4] and S['g'] == [0, 2, 8, 26, 27]
for tau, cexp in (({1: 1, 2: 2}, (36, 3, 9, F(153, 2))), ({1: 2, 2: 1}, (36, 9, 3, F(153, 2)))):
    c2, r2 = centre2(S, tau)
    c = tuple(F(v, 2) for v in c2); r = F(r2, 2)
    assert c == cexp and r == F(249, 2)
    dch = [sum(abs(ci - pi) for ci, pi in zip(c, p)) for p in S['chain']]
    dq = sum(abs(ci - qi) for ci, qi in zip(c, S['tests'][0]['q']))
    print('k=2 tau', tau, 'centre', [str(v) for v in c], 'r', r, 'dist chain', [str(v) for v in dch], 'dist q', dq, 'q-r', dq - r)
    assert all(v == r for v in dch) and abs(dq - r) == 3
# the worked example: T = {p0, p2, q}
tau = tau_of_bits(S, (1,))
c, rp, r, SC = perturbed(S, tau, [1, -1, 1, -1, -1])
print('k=2 example T={p0,p2,q}: c\' =', [str(F(v, SC)) for v in c], "r' =", F(rp, SC),
      'dist:', [str(F(l1s(c, p, SC), SC)) for p in S['chain'] + [S['tests'][0]['q']]])
assert [F(v, SC) for v in c] == [F(359, 10), F(89, 10), F(31, 10), F(153, 2)] and F(rp, SC) == F(249, 2)

# ---------- (ii) all k ----------
for k in range(1, KMAX + 1):
    S = build(k)
    P = S['chain'] + [T['q'] for T in S['tests']]
    n = len(P); mk = len(S['tests'])
    assert mk == m_rec(k) == digit_sum_m(k) and n == k + 3 + mk and len(set(P)) == n
    assert all(all(isinstance(v, int) for v in p) for p in P)
    # Lemma 1 for all permutations (k <= 6)
    if k <= 6:
        for perm in itertools.permutations(range(1, k + 1)):
            tau = {i + 1: perm[i] for i in range(k)}
            c2, r2 = centre2(S, tau)
            assert all(sum(abs(ci - 2 * pi) for ci, pi in zip(c2, p)) == r2 for p in S['chain'])
            # (i): centre strictly inside the box, at distance >= 1/2 (i.e. >= 1 after doubling)
            s = {0: 0, k + 1: k + 1}; s.update(tau)
            for i in range(k + 2):
                lo, hi = 2 * S['chain'][s[i]][i], 2 * S['chain'][s[i] + 1][i]
                assert lo + 1 <= c2[i] <= hi - 1
    # Lemma 4 and Theorem 1 for all bit vectors / all subsets
    minmargin = None; minextra = None; seen = 0
    for x in itertools.product((0, 1), repeat=mk):
        tau = tau_of_bits(S, x)
        c2, r2 = centre2(S, tau)
        for bit, T in zip(x, S['tests']):
            dq = sum(abs(ci - 2 * qi) for ci, qi in zip(c2, T['q'])) - r2      # twice (dist - r)
            assert (dq <= -6) if bit else (dq >= 6)
            assert T['gap'] - T['leak'] >= 3
        for sig in itertools.product((1, -1), repeat=k + 3):
            c, rp, r, SC = perturbed(S, tau, list(sig))
            assert rp > 0
            for j, p in enumerate(S['chain']):
                dd = l1s(c, p, SC) - rp
                assert dd == -2 * sig[j]                      # = -eps*sigma_j (scaled: eps*SC = 2)
                minmargin = abs(dd) if minmargin is None else min(minmargin, abs(dd))
            for bit, T in zip(x, S['tests']):
                dd = l1s(c, T['q'], SC) - rp
                assert (dd < 0) if bit else (dd > 0)
                minextra = abs(dd) if minextra is None else min(minextra, abs(dd))
            seen += 1
    assert seen == 2 ** n
    SC = 2 * (2 * k + 6)
    print(f'k={k} d={k+2} n={n} m(k)={mk}: all 2^{n}={seen} subsets realised, each by one ball; '
          f'min margin chain {F(minmargin, SC)} (=1/(2k+6)), extras {F(minextra, SC) if minextra is not None else "-"}; '
          f'max |coordinate| {max(abs(v) for p in P for v in p)}')
print('OK')
