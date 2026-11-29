# Second implementation of the point set of the main theorem (printed parametrisation) and of its balls, written from
# the text of the definitions only; it imports no other program of the package.  Used by second_exhaustive.py,
# fixed_radius/fixed_radius_exhaustive.py and spheres/chain_spheres.py.
# Exact arithmetic: everything is multiplied by SC = 2*(2k+6), so centres, radii and epsilon = 1/(2k+6) are integers.
from itertools import product


def m_rec(k):
    return 0 if k <= 1 else k // 2 + m_rec(k // 2) + m_rec(k - k // 2)


def build(k):
    """Return dict with chain, extras (with their test data), tests in tree order, and the constants of Lemma 1."""
    assert k >= 1
    u = {j: 3 ** j for j in range(1, k + 1)}
    g = [0] + [3 ** j - 1 for j in range(1, k + 2)] + [3 ** (k + 1)]          # g_0 .. g_{k+2}
    gam = [g[j + 1] - g[j] for j in range(k + 2)]
    assert gam[0] == 2 and gam[k + 1] == 1 and all(gam[j] == 2 * 3 ** j for j in range(1, k + 1))
    a = [4 * k * 3 ** k + 2 * k + 1] + [2 * k * 3 ** k + 2 - (2 * j - k) * gam[j] for j in range(1, k + 1)] + [1]
    b = [1] + [2 * k * 3 ** k] * k + [k + 2]
    assert all(v >= 1 for v in a) and all(v >= 1 for v in b)
    A = [sum(a[:j]) for j in range(k + 3)]
    beta = [sum(b[:j]) for j in range(k + 3)]
    chain = [tuple([A[j]] + [g[j]] * k + [beta[j]]) for j in range(k + 3)]
    # butterfly tree: nodes (B, depth); tests (B, t)
    tests = []                                   # each: dict(B, Bp, depth, t, lam, L, q)
    nodes = []                                   # in top-down order (parents before children)

    def rec(B, depth):
        n = len(B)
        nodes.append((tuple(B), depth))
        if n < 2:
            return
        Bp, Bpp = B[: n // 2], B[n // 2:]
        for t in range(1, n // 2 + 1):
            lam = (2 * t - 1) * 2 ** depth
            assert 1 <= lam <= k - 1
            L = 2 * 3 ** lam
            gap = L - u[lam]
            Dmax = sum(L - u[(2 * tp - 2) * 2 ** depth + 1] for tp in range(1, t))
            Dmin = sum(L - u[2 * tp * 2 ** depth] for tp in range(1, t))
            q0 = Dmax + Dmin + gap - len(Bp) * L
            y = [L if i in Bp else 0 for i in range(1, k + 1)]
            tests.append(dict(B=tuple(B), Bp=tuple(Bp), depth=depth, t=t, lam=lam, L=L, gap=gap,
                              leak=Dmax - Dmin, q=tuple([q0] + y + [0])))
        rec(Bp, depth + 1)
        rec(Bpp, depth + 1)

    rec(list(range(1, k + 1)), 0)
    assert len(tests) == m_rec(k)
    c0 = 2 * k * 3 ** k
    clast2 = 2 * beta[k + 1] + 2 * k + 3          # twice the last coordinate of every centre
    r2 = 2 * c0 + 2 * sum(u.values()) + clast2    # twice the common radius
    return dict(k=k, d=k + 2, u=u, g=g, gam=gam, a=a, b=b, A=A, beta=beta, chain=chain, tests=tests,
                nodes=nodes, c0=c0, clast2=clast2, r2=r2)


def tau_of_bits(S, x):
    """Permutation tau_x coded by the bits: x = tuple of bits indexed like S['tests']. Returns dict coordinate -> level."""
    k = S['k']
    idx = {(T['B'], T['t']): i for i, T in enumerate(S['tests'])}
    tau = {}

    def rec(B, levels):
        n = len(B)
        assert len(levels) == n
        if n == 1:
            tau[B[0]] = levels[0]
            return
        Bp, Bpp = B[: n // 2], B[n // 2:]
        lp, lpp = [], []
        for t in range(1, n // 2 + 1):
            lo, hi = levels[2 * t - 2], levels[2 * t - 1]
            if x[idx[(tuple(B), t)]]:
                lp.append(hi); lpp.append(lo)
            else:
                lp.append(lo); lpp.append(hi)
        if n % 2:
            lpp.append(levels[-1])
        rec(Bp, sorted(lp)); rec(Bpp, sorted(lpp))

    rec(list(range(1, k + 1)), list(range(1, k + 1)))
    assert sorted(tau.values()) == list(range(1, k + 1))
    return tau


def centre2(S, tau):
    """Twice the centre c^tau (integers) and twice the radius."""
    k = S['k']
    return [2 * S['c0']] + [2 * S['u'][tau[i]] for i in range(1, k + 1)] + [S['clast2']], S['r2']


def perturbed(S, tau, sigma):
    """Ball (c', r') of Lemma 2 with eps = 1/(2k+6), scaled by SC = 2(2k+6). sigma = list of +-1, index 0..k+2."""
    k = S['k']
    SC2 = 2 * k + 6                               # factor on top of the factor 2
    c2, r2 = centre2(S, tau)
    c = [v * SC2 for v in c2]                     # scaled by SC = 2*(2k+6)
    r = r2 * SC2
    inv = {tau[i]: i for i in tau}                # level -> coordinate
    coord_of_step = [0] + [inv[j] for j in range(1, k + 1)] + [k + 1]
    eps = 2                                       # eps * SC = 2
    delta_sum = 0
    for j in range(k + 2):
        dlt = (sigma[j + 1] - sigma[j]) // 2 * eps
        c[coord_of_step[j]] += dlt
        delta_sum += dlt
    rp = r + delta_sum + eps * sigma[0]
    return c, rp, r, 2 * SC2                      # centre, radius r', unperturbed radius r, scale


def l1s(c, p, SC):
    return sum(abs(ci - SC * pi) for ci, pi in zip(c, p))
