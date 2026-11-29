"""The fixed-radius corollary, second program: written from the definitions of the point set only; it imports nothing.
Exact arithmetic (Fraction). Checks:
 (A) the k=2 instance of the main theorem (points, the two spheres, 64/64 with the balls of the perturbation lemma).
 (B) the corollary: P minus p_0 shattered by balls of ONE radius r (closed formula), k=1..K exhaustive,
     margins, count of points, distinctness; also checks that with p_0 kept the same-radius family of
     Lemma 2 forces the pattern of p_0.
 (C) independent of Lemma 2: brute "from the definition" - for each subset T, the ball (c', r) is tested
     against every point by the l1 distance only.
usage: fixed_radius_second.py K OUT.log      (k = 1..K; K = 5 in the reference run; the lines are printed and also written to OUT.log)
"""
import sys
from fractions import Fraction as F
from itertools import product, permutations

def m_rec(k):
    return 0 if k <= 1 else k // 2 + m_rec(k // 2) + m_rec(k - k // 2)

def build(k):
    d = k + 2
    g = [0] + [3 ** j - 1 for j in range(1, k + 2)] + [3 ** (k + 1)]
    gam = [g[j + 1] - g[j] for j in range(k + 2)]
    assert gam[0] == 2 and gam[k + 1] == 1 and all(gam[j] == 2 * 3 ** j for j in range(1, k + 1))
    a = [4 * k * 3 ** k + 2 * k + 1] + [2 * k * 3 ** k + 2 - (2 * j - k) * gam[j] for j in range(1, k + 1)] + [1]
    b = [1] + [2 * k * 3 ** k] * k + [k + 2]
    assert all(v >= 1 for v in a + b)
    A = [sum(a[:j]) for j in range(k + 3)]
    B = [sum(b[:j]) for j in range(k + 3)]
    chain = [tuple([A[j]] + [g[j]] * k + [B[j]]) for j in range(k + 3)]
    # tree
    tests = []  # (block(list of middle coords), depth, t)
    def rec(block, depth):
        n = len(block)
        if n < 2:
            return
        h = n // 2
        for t in range(1, h + 1):
            tests.append((tuple(block), depth, t))
        rec(block[:h], depth + 1)
        rec(block[h:], depth + 1)
    rec(list(range(1, k + 1)), 0)
    extras = []
    for (blk, depth, t) in tests:
        n = len(blk); h = n // 2; Bp = blk[:h]
        lam = (2 * t - 1) * 2 ** depth
        L = 2 * 3 ** lam
        Dmax = sum(L - 3 ** ((2 * tp - 2) * 2 ** depth + 1) for tp in range(1, t))
        Dmin = sum(L - 3 ** (2 * tp * 2 ** depth) for tp in range(1, t))
        q0 = Dmax + Dmin + 3 ** lam - h * L
        y = [L if i in Bp else 0 for i in range(1, k + 1)]
        extras.append(tuple([q0] + y + [0]))
    beta_k1 = B[k + 1]
    return dict(k=k, d=d, chain=chain, extras=extras, tests=tests, beta_k1=beta_k1)

def tau_from_bits(k, tests, bits):
    """top-down assignment of levels; bits: dict test->0/1. returns tau[i] for middle i (1..k)."""
    tau = {}
    bitmap = {tst: bt for tst, bt in zip(tests, bits)}
    def rec(block, depth, levels):
        n = len(block)
        if n == 1:
            tau[block[0]] = levels[0]
            return
        h = n // 2
        lo, hi = [], []
        for t in range(1, h + 1):
            l1, l2 = levels[2 * t - 2], levels[2 * t - 1]
            if bitmap[(tuple(block), depth, t)] == 1:
                lo.append(l2); hi.append(l1)   # B' receives upper
            else:
                lo.append(l1); hi.append(l2)
        if n % 2 == 1:
            hi.append(levels[-1])
        rec(block[:h], depth + 1, sorted(lo))
        rec(block[h:], depth + 1, sorted(hi))
    if k >= 1:
        rec(list(range(1, k + 1)), 0, list(range(1, k + 1)))
    return tau

def l1(c, p):
    return sum(abs(F(ci) - pi) for ci, pi in zip(c, p))

def centre(k, tau, beta_k1):
    return [F(2 * k * 3 ** k)] + [F(3 ** tau[i]) for i in range(1, k + 1)] + [F(beta_k1) + k + F(3, 2)]

def run(k, out):
    D = build(k)
    d = k + 2
    chain, extras, tests = D['chain'], D['extras'], D['tests']
    mk = m_rec(k)
    assert len(extras) == mk
    P = chain + extras
    assert len(set(P)) == k + 3 + mk
    r_formula = F(2 * k * (k + 1) * 3 ** k) + F(3 ** (k + 1) - 3, 2) + k + F(5, 2)
    eps = F(1, 2 * k + 6)
    pts = chain[1:] + extras           # P minus p_0
    n = len(pts)
    assert n == d + m_rec(d - 2)
    seen = set()
    min_chain = None; min_extra = None
    radii = set()
    p0_forced_ok = True
    for bits in product((0, 1), repeat=mk):
        tau = tau_from_bits(k, tests, bits)
        assert sorted(tau.values()) == list(range(1, k + 1))
        c = centre(k, tau, D['beta_k1'])
        r = sum(c)
        assert r == r_formula, (r, r_formula)
        # Lemma 1 check from the definition
        assert all(l1(c, p) == r for p in chain)
        # s, i_j
        s = {0: 0, k + 1: k + 1}
        for i in range(1, k + 1):
            s[i] = tau[i]
        inv = {s[i]: i for i in s}
        for sig_rest in product((1, -1), repeat=k + 2):   # sigma_1..sigma_{k+2}
            sig = [-sig_rest[-1]] + list(sig_rest)         # sigma_0 := -sigma_{k+2}
            cp = list(c)
            for j in range(k + 2):
                cp[inv[j]] += eps * F(sig[j + 1] - sig[j], 2)
            rp = r + sum(x - y for x, y in zip(cp, c)) + eps * sig[0]
            assert rp == r
            radii.add(rp)
            pat = []
            for idx, p in enumerate(pts):
                dist = l1(cp, p) - r
                assert dist != 0
                pat.append(dist < 0)
                mg = abs(dist)
                if idx < k + 2:
                    min_chain = mg if min_chain is None else min(min_chain, mg)
                    assert (dist < 0) == (sig[idx + 1] == 1) and mg == eps
                else:
                    min_extra = mg if min_extra is None else min(min_extra, mg)
                    assert (dist < 0) == (bits[idx - (k + 2)] == 1)
            # p_0 pattern is forced = opposite of p_{k+2}
            d0 = l1(cp, chain[0]) - r
            if not ((d0 < 0) == (sig[0] == 1) and abs(d0) == eps):
                p0_forced_ok = False
            key = tuple(pat)
            assert key not in seen
            seen.add(key)
    assert len(seen) == 2 ** n
    assert len(radii) == 1
    line = (f"k={k} d={d} |P\\p0|={n} (=d+m(d-2)={d + m_rec(d - 2)}) subsets={len(seen)}/{2 ** n} "
            f"single radius r={r_formula} min margin chain={min_chain} extra={min_extra} "
            f"p0 forced (pattern of p0 = complement of p_(k+2)): {p0_forced_ok}")
    print(line); out.write(line + "\n"); out.flush()

def k2_instance(out):
    D = build(2)
    P_claim = [(0, 0, 0, 0), (77, 2, 2, 1), (115, 8, 8, 37), (117, 26, 26, 73), (118, 27, 27, 77), (-3, 6, 0, 0)]
    P = D['chain'] + D['extras']
    ok_pts = (P == P_claim)
    c1 = (36, 3, 9, F(153, 2)); c2 = (36, 9, 3, F(153, 2)); R = F(249, 2)
    ok_s = all(l1(c1, p) == R and l1(c2, p) == R for p in P[:5])
    d1 = l1(c1, P[5]) - R; d2 = l1(c2, P[5]) - R
    # k=1
    D1 = build(1)
    ok_k1 = (D1['chain'] + D1['extras'] == [(0, 0, 0), (15, 2, 1), (17, 8, 7), (18, 9, 10)])
    # exhaustive 64/64 via "+-1/10 moves": brute force over centres c + (1/10)*v, v in {-1,0,1}^4, radii r + j/10
    eps = F(1, 10)
    got = {}
    for cc in (c1, c2):
        for v in product((-1, 0, 1), repeat=4):
            cp = [F(x) + eps * vi for x, vi in zip(cc, v)]
            for jr in range(-5, 6):
                rp = R + eps * jr
                ds = [l1(cp, p) - rp for p in P]
                if any(x == 0 for x in ds):
                    continue
                mg = min(abs(x) for x in ds)
                key = tuple(x < 0 for x in ds)
                if key not in got or got[key] < mg:
                    got[key] = mg
    line = (f"k=2 instance: points equal={ok_pts}; 5 chain pts on both spheres r=249/2: {ok_s}; "
            f"6th point: dist-r = {d1} (centre 1), {d2} (centre 2); k=1 points equal={ok_k1}; "
            f"brute grid (centres c^tau + (1/10){{-1,0,1}}^4, radii r + j/10): {len(got)}/64 subsets, "
            f"min best margin {min(got.values()) if got else None}")
    print(line); out.write(line + "\n")
    # Theorem-1 style full check for k=2 with Lemma 2 balls (sigma_0 free): 64/64
    k = 2
    seen = set()
    for bits in product((0, 1), repeat=1):
        tau = tau_from_bits(k, D['tests'], bits)
        c = centre(k, tau, D['beta_k1']); r = sum(c)
        s = {0: 0, 3: 3, 1: tau[1], 2: tau[2]}; inv = {s[i]: i for i in s}
        for sig in product((1, -1), repeat=5):
            cp = list(c)
            for j in range(4):
                cp[inv[j]] += eps * F(sig[j + 1] - sig[j], 2)
            rp = r + sum(x - y for x, y in zip(cp, c)) + eps * sig[0]
            ds = [l1(cp, p) - rp for p in P]
            assert min(abs(x) for x in ds) >= eps
            seen.add(tuple(x < 0 for x in ds))
    line = f"k=2 Lemma-2 balls (eps=1/10): {len(seen)}/64 subsets, margins >= 1/10"
    print(line); out.write(line + "\n")

if __name__ == "__main__":
    if len(sys.argv) != 3 or not sys.argv[1].isdigit(): sys.exit("usage: fixed_radius_second.py K OUT.log      (k = 1..K; K = 5 in the reference run)")
    kmax = int(sys.argv[1]) if len(sys.argv) > 1 else 5
    with open(sys.argv[2], "w") as out:
        k2_instance(out)
        for k in range(1, kmax + 1):
            run(k, out)
