# Construction-agnostic check: a MILP over the coordinate-order cells searches a ball for a given subset; the ball is
# then verified in exact rationals. Imports no other program of the package. build_points re-implements the point set
# from the parameter definitions printed in the paper.
# A MILP answer "infeasible" is never used as a proof (false "infeasible" answers were measured; see README.md).
from fractions import Fraction
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix


def m_of(k):
    return sum(bin(i).count("1") for i in range(k))


def build_points(k):
    """The point set of the paper, re-implemented. Returns (chain, extras, tests); chain and extras are lists of int tuples."""
    u = {j: 3 ** j for j in range(1, k + 1)}
    g = [0] + [3 ** j - 1 for j in range(1, k + 2)] + [3 ** (k + 1)]
    gam = [g[j + 1] - g[j] for j in range(k + 2)]
    a = [4 * k * 3 ** k + 2 * k + 1]
    b = [1]
    for j in range(1, k + 1):
        bj = 2 * k * 3 ** k
        aj = bj + 2 - (2 * j - k) * gam[j]
        assert aj >= 2
        a.append(aj)
        b.append(bj)
    a.append(1)
    b.append(k + 2)
    A = [sum(a[:j]) for j in range(k + 3)]
    B = [sum(b[:j]) for j in range(k + 3)]
    chain = [tuple([A[j]] + [g[j]] * k + [B[j]]) for j in range(k + 3)]
    extras = []
    tests = []

    def rec(Bset, delta):
        n = len(Bset)
        if n < 2:
            return
        h = n // 2
        B1, B2 = Bset[:h], Bset[h:]
        for t in range(1, h + 1):
            lam = (2 * t - 1) * 2 ** delta
            assert 1 <= lam <= k, (k, Bset, delta, t, lam)
            L = 2 * 3 ** lam
            gap = L - u[lam]
            Dmax = sum(L - u[(2 * tp - 2) * 2 ** delta + 1] for tp in range(1, t))
            Dmin = sum(L - u[2 * tp * 2 ** delta] for tp in range(1, t))
            q0 = Dmax + Dmin + gap - len(B1) * L
            y = [L if i in B1 else 0 for i in range(1, k + 1)]
            extras.append(tuple([q0] + y + [0]))
            tests.append((tuple(Bset), delta, t, lam))
        rec(B1, delta + 1)
        rec(B2, delta + 1)

    rec(list(range(1, k + 1)), 0)
    assert len(extras) == m_of(k), (len(extras), m_of(k))
    return chain, extras, tests


class ShatterMILP:
    """Decide, for a point set P in Z^d and T subset of P, whether an l1-ball realises T with margin eta.
    Cells: per coordinate, the intervals between consecutive distinct coordinate values (outer cells
    truncated at distance M). In a cell |c_i - p_i| is linear; exact disaggregated formulation."""

    def __init__(self, P, M=None):
        self.P = [tuple(int(x) for x in p) for p in P]
        n, d = len(P), len(P[0])
        self.n, self.d = n, d
        rng = sum(max(p[i] for p in P) - min(p[i] for p in P) for i in range(d))
        self.M = M if M is not None else 4 * rng + 10
        self.vals = []
        self.off_z = []
        self.off_y = []
        nv = 0
        for i in range(d):
            v = sorted(set(p[i] for p in P))
            ext = [v[0] - self.M] + v + [v[-1] + self.M]
            self.vals.append(ext)
            S = len(v) + 1
            self.off_z.append(nv)
            self.off_y.append(nv + S)
            nv += 2 * S
        self.ir = nv
        self.nv = nv + 1
        # structural constraints
        rows = []
        lo = []
        hi = []
        nrow = sum(2 * (len(self.vals[i]) - 1) + 1 for i in range(d))
        Amat = lil_matrix((nrow, self.nv))
        r = 0
        for i in range(d):
            ext = self.vals[i]
            S = len(ext) - 1
            for s in range(S):
                # y - v_s z >= 0
                Amat[r, self.off_y[i] + s] = 1
                Amat[r, self.off_z[i] + s] = -ext[s]
                lo.append(0); hi.append(np.inf); r += 1
                # y - v_{s+1} z <= 0
                Amat[r, self.off_y[i] + s] = 1
                Amat[r, self.off_z[i] + s] = -ext[s + 1]
                lo.append(-np.inf); hi.append(0); r += 1
            for s in range(S):
                Amat[r, self.off_z[i] + s] = 1
            lo.append(1); hi.append(1); r += 1
        self.A_struct = Amat.tocsr()
        self.lo_s = np.array(lo, float)
        self.hi_s = np.array(hi, float)
        # distance rows
        D = lil_matrix((n, self.nv))
        for a, p in enumerate(self.P):
            for i in range(d):
                ext = self.vals[i]
                S = len(ext) - 1
                j = ext.index(p[i])  # p_i = ext[j], 1 <= j <= S-... ; cell s = [ext[s], ext[s+1]]
                for s in range(S):
                    if s >= j:
                        D[a, self.off_y[i] + s] += 1
                        D[a, self.off_z[i] + s] += -p[i]
                    else:
                        D[a, self.off_y[i] + s] += -1
                        D[a, self.off_z[i] + s] += p[i]
            D[a, self.ir] = -1
        self.D = D.tocsr()
        integ = np.zeros(self.nv)
        lb = np.full(self.nv, -np.inf)
        ub = np.full(self.nv, np.inf)
        for i in range(d):
            S = len(self.vals[i]) - 1
            integ[self.off_z[i]:self.off_z[i] + S] = 1
            lb[self.off_z[i]:self.off_z[i] + S] = 0
            ub[self.off_z[i]:self.off_z[i] + S] = 1
        lb[self.ir] = 0
        self.integ = integ
        self.bounds = Bounds(lb, ub)

    def solve(self, mask, eta, time_limit=60.0):
        """mask: bit a set <=> point a must be inside. Returns (status, c_float, r_float)."""
        n = self.n
        lo = np.empty(n); hi = np.empty(n)
        for a in range(n):
            if (mask >> a) & 1:
                lo[a] = -np.inf; hi[a] = -eta      # dist - r <= -eta
            else:
                lo[a] = eta; hi[a] = np.inf        # dist - r >= eta
        cons = [LinearConstraint(self.A_struct, self.lo_s, self.hi_s), LinearConstraint(self.D, lo, hi)]
        res = milp(c=np.zeros(self.nv), constraints=cons, integrality=self.integ, bounds=self.bounds,
                   options={"time_limit": time_limit, "presolve": True})
        if res.status == 0 and res.x is not None:
            c = []
            for i in range(self.d):
                S = len(self.vals[i]) - 1
                c.append(float(res.x[self.off_y[i]:self.off_y[i] + S].sum()))
            return "feasible", c, float(res.x[self.ir])
        if res.status == 2:
            return "infeasible", None, None
        return "other:%d:%s" % (res.status, res.message), None, None


def exact_check(P, mask, c_float, denom=None):
    """Exact rational verification. Centre = exact rational value of the floats (optionally rounded to
    a grid 1/denom). Returns exact half-gap h = (min_out - max_in)/2 (Fraction) and r = midpoint.
    The ball B[c, r] then realises the subset with margin h (closed and open) iff h > 0."""
    if denom:
        c = [Fraction(round(x * denom), denom) for x in c_float]
    else:
        c = [Fraction(x) for x in c_float]
    dist = [sum(abs(c[i] - p[i]) for i in range(len(c))) for p in P]
    ins = [dist[a] for a in range(len(P)) if (mask >> a) & 1]
    outs = [dist[a] for a in range(len(P)) if not (mask >> a) & 1]
    if not ins:
        mi = min(outs)
        r = mi / 2
        return mi / 2, c, r      # ball of radius r>0 excluding all, margin mi/2
    if not outs:
        ma = max(ins)
        return Fraction(1), c, ma + 1
    ma, mi = max(ins), min(outs)
    return (mi - ma) / 2, c, (mi + ma) / 2
