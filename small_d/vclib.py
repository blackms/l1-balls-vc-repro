# Shattering by l1-balls: heuristic pattern discovery (exact integer arithmetic on a 1/SC lattice of centres),
# MILP completion (float, search only) and exact certificates (fractions).
# Families:
#   mode "gen"          : all balls B(c, r), r > 0.
#   mode ("pt", t)      : balls with r = ||c||_1 + t  (signed depth t of the origin; t = 0 : origin on the sphere).
# A pattern is the bitmask of the points strictly inside; a centre realises T (gen) iff max_{T} D < min_{out} D,
# and (pt, t) iff D_i < ||c|| + t for i in T and D_u > ||c|| + t otherwise (strict).
import itertools, numpy as np
from fractions import Fraction as F
SC = 64

def _gen_masks(C, PS):
    # C: (m, d) int64 lattice centres (true centre = C / SC); PS = SC * P.  returns masks (m, n-1) and validity
    D = np.abs(C[:, None, :] - PS[None, :, :]).sum(axis=2)
    order = np.argsort(D, axis=1, kind="stable"); Ds = np.take_along_axis(D, order, axis=1)
    cum = np.cumsum(np.left_shift(1, order), axis=1)
    valid = Ds[:, :-1] < Ds[:, 1:]
    return cum[:, :-1], valid

def _pt_masks(C, PS, tS):
    D = np.abs(C[:, None, :] - PS[None, :, :]).sum(axis=2) - np.abs(C).sum(axis=1)[:, None] - tS
    valid = (D != 0).all(axis=1) & (np.abs(C).sum(axis=1) + tS > 0)
    n = PS.shape[0]
    masks = ((D < 0) * np.left_shift(1, np.arange(n))[None, :]).sum(axis=1)
    return masks, valid

class Finder:
    def __init__(self, P, mode="gen", rng=None):
        self.P = np.array(P, dtype=np.int64); self.n, self.d = self.P.shape
        self.PS = self.P * SC; self.mode = mode; self.rng = rng or np.random.default_rng(0)
        self.cent = {}                                  # mask -> lattice centre (tuple)
        self.full = 1 << self.n
        if mode != "gen": self.tS = int(round(mode[1] * SC))
    def _add(self, C):
        if self.mode == "gen":
            M, V = _gen_masks(C, self.PS); idx = np.nonzero(V)
            ms = M[idx]; rows = idx[0]
        else:
            M, V = _pt_masks(C, self.PS, self.tS); rows = np.nonzero(V)[0]; ms = M[rows]
        new = 0
        if len(ms) == 0: return 0
        um, first = np.unique(ms, return_index=True)
        for m, f in zip(um.tolist(), first.tolist()):
            if m not in self.cent: self.cent[m] = tuple(int(x) for x in C[rows[f]]); new += 1
        return new
    def target(self):
        return self.full - 2 if self.mode == "gen" else self.full       # gen: empty and full are always realisable
    def count(self):
        if self.mode == "gen": return len([m for m in self.cent if 0 < m < self.full - 1])
        return len(self.cent)
    def missing(self):
        rng_ = range(1, self.full - 1) if self.mode == "gen" else range(self.full)
        return [m for m in rng_ if m not in self.cent]
    def grid(self, extra=()):
        vals = []
        for j in range(self.d):
            col = sorted(set(self.PS[:, j].tolist()) | ({0} if self.mode != "gen" else set()))
            v = set(col) | {(a + b) // 2 for a, b in zip(col, col[1:])} | {col[0] - SC, col[-1] + SC}
            for e in extra: v |= {a + (b - a) * e[0] // e[1] for a, b in zip(col, col[1:])}
            vals.append(np.array(sorted(v), dtype=np.int64))
        tot = int(np.prod([len(v) for v in vals])); new = 0
        mesh = np.stack(np.meshgrid(*vals, indexing="ij"), axis=-1).reshape(-1, self.d)
        for s in range(0, tot, 200000): new += self._add(mesh[s:s + 200000])
        return new
    def walk(self, rounds=6, per=6, scales=(1, 4, 16, 64, 256)):
        for _ in range(rounds):
            if self.count() >= self.target() or not self.cent: break
            base = np.array(list(self.cent.values()), dtype=np.int64)
            reps = [base]
            for s in scales:
                for _ in range(per):
                    reps.append(base + self.rng.integers(-s, s + 1, size=base.shape))
                    k = self.rng.integers(self.d, size=len(base)); Q = base.copy()
                    Q[np.arange(len(base)), k] += self.rng.integers(-4 * s, 4 * s + 1, size=len(base)); reps.append(Q)
            C = np.concatenate(reps)
            self._add(C)
    def boxsample(self, s=20, chunk=400000):
        # s uniform random lattice centres in every box of the coordinate grid (plus one outer layer per side)
        edges = []
        for j in range(self.d):
            col = sorted(set(self.PS[:, j].tolist()) | ({0} if self.mode != "gen" else set()))
            w = max(col[-1] - col[0], SC)
            e = [col[0] - w] + col + [col[-1] + w]
            edges.append((np.array(e[:-1], dtype=np.int64), np.array(e[1:], dtype=np.int64)))
        lows = np.stack(np.meshgrid(*[e[0] for e in edges], indexing="ij"), axis=-1).reshape(-1, self.d)
        highs = np.stack(np.meshgrid(*[e[1] for e in edges], indexing="ij"), axis=-1).reshape(-1, self.d)
        new = 0
        for _ in range(s):
            for a in range(0, len(lows), chunk):
                lo = lows[a:a + chunk]; hi = highs[a:a + chunk]
                new += self._add(self.rng.integers(lo, hi + 1))
            if self.count() >= self.target(): break
        return new
    def run(self, grid_extra=(), rounds=6, s=20):
        self.grid(grid_extra)
        if self.count() < self.target(): self.boxsample(s)
        if self.count() < self.target(): self.walk(rounds=rounds)
        return self.count()

# ---------- MILP (float; used only to find centres, which are then re-verified exactly) ----------
def milp_pattern(P, mask, mode="gen", time_limit=20.0):
    from scipy.optimize import milp, LinearConstraint, Bounds
    P = np.array(P, dtype=float); n, d = P.shape
    pts = [P[i] for i in range(n)]; inn = [i for i in range(n) if mask >> i & 1]; out = [i for i in range(n) if not mask >> i & 1]
    pointed = mode != "gen"; t = float(mode[1]) if pointed else 0.0
    lo = np.minimum(P.min(axis=0), 0 if pointed else np.inf) - 1; hi = np.maximum(P.max(axis=0), 0 if pointed else -np.inf) + 1
    M = 2 * float((hi - lo).max()) + 4
    # variables: c (d), r (1), delta (1), then per convex-side point a (d), per reverse-side point b (d), z (d binaries)
    conv = list(inn) + (["O"] if pointed else []); rev = list(out) + (["O"] if pointed else [])
    nv = d + 2 + d * len(conv) + 2 * d * len(rev)
    ia = lambda k, j: d + 2 + d * k + j
    ib = lambda k, j: d + 2 + d * len(conv) + 2 * d * k + j
    iz = lambda k, j: d + 2 + d * len(conv) + 2 * d * k + d + j
    R, DL = d, d + 1
    rows = []; lb = []; ub = []
    def add(coefs, l, u):
        r = np.zeros(nv)
        for i, v in coefs: r[i] += v
        rows.append(r); lb.append(l); ub.append(u)
    q = lambda k: (np.zeros(d) if k == "O" else P[k])
    for k, pt in enumerate(conv):
        for j in range(d):
            add([(ia(k, j), 1), (j, -1)], -q(pt)[j], np.inf)       # a >= c - q
            add([(ia(k, j), 1), (j, 1)], q(pt)[j], np.inf)         # a >= q - c
    for k, pt in enumerate(rev):
        for j in range(d):
            add([(ib(k, j), 1), (j, -1), (iz(k, j), M)], -np.inf, -q(pt)[j] + M)   # b <= c - q + M(1-z)
            add([(ib(k, j), 1), (j, 1), (iz(k, j), -M)], -np.inf, q(pt)[j])        # b <= q - c + M z
    if not pointed:
        for k, pt in enumerate(conv): add([(ia(k, j), 1) for j in range(d)] + [(R, -1), (DL, 1)], -np.inf, 0)      # A_i <= r - delta
        for k, pt in enumerate(rev): add([(ib(k, j), 1) for j in range(d)] + [(R, -1), (DL, -1)], 0, np.inf)      # B_u >= r + delta
    else:
        kO_c = conv.index("O"); kO_r = rev.index("O")
        for k, pt in enumerate(conv):
            if pt == "O": continue
            add([(ia(k, j), 1) for j in range(d)] + [(ib(kO_r, j), -1) for j in range(d)] + [(DL, 1)], -np.inf, t)   # A_i <= B_O + t - delta
        for k, pt in enumerate(rev):
            if pt == "O": continue
            add([(ib(k, j), 1) for j in range(d)] + [(ia(kO_c, j), -1) for j in range(d)] + [(DL, -1)], t, np.inf)   # B_u >= A_O + t + delta
        add([(ib(kO_r, j), 1) for j in range(d)], -t + 1e-6, np.inf)                                                 # radius > 0
    l = np.full(nv, -np.inf); u = np.full(nv, np.inf); integ = np.zeros(nv)
    l[:d] = lo; u[:d] = hi; l[R] = 0; u[R] = 4 * M * d; l[DL] = -M * d; u[DL] = M * d
    for k in range(len(conv)):
        for j in range(d): l[ia(k, j)] = 0; u[ia(k, j)] = 2 * M
    for k in range(len(rev)):
        for j in range(d): l[ib(k, j)] = -4 * M; u[ib(k, j)] = 2 * M; l[iz(k, j)] = 0; u[iz(k, j)] = 1; integ[iz(k, j)] = 1
    cobj = np.zeros(nv); cobj[DL] = -1
    res = milp(cobj, constraints=LinearConstraint(np.array(rows), np.array(lb), np.array(ub)), bounds=Bounds(l, u), integrality=integ,
               options={"time_limit": time_limit, "mip_rel_gap": 1e-9})
    if res.x is None: return None, None, res.status
    return res.x[:d], float(res.x[DL]), res.status

# ---------- exact verification ----------
def realises(P, mask, c, mode="gen"):
    """exact check with fractions: does centre c (list of Fractions) realise pattern mask? returns (ok, radius)"""
    n = len(P); d = len(P[0]); c = [F(x) for x in c]
    D = [sum(abs(c[j] - P[i][j]) for j in range(d)) for i in range(n)]
    inn = [D[i] for i in range(n) if mask >> i & 1]; out = [D[i] for i in range(n) if not mask >> i & 1]
    if mode == "gen":
        if not inn: return True, None
        if not out: return True, max(inn) + 1
        if max(inn) < min(out): return True, (max(inn) + min(out)) / 2
        return False, None
    r = sum(abs(x) for x in c) + F(mode[1]).limit_denominator(10**6)
    return (r > 0 and all(x < r for x in inn) and all(x > r for x in out)), r

def complete(P, mode="gen", rng=None, use_milp=True, time_limit=20.0, verbose=False, rounds=8):
    """returns (certificate dict mask -> centre as Fractions, list of masks not realised (MILP says infeasible or unknown))"""
    f = Finder(P, mode, rng); f.run(rounds=rounds)
    cert = {m: [F(x, SC) for x in c] for m, c in f.cent.items()}
    miss = f.missing(); bad = []
    if use_milp:
        for m in miss:
            c, delta, st = milp_pattern(P, m, mode, time_limit)
            ok = False
            if c is not None and delta is not None and delta > 1e-7:
                for den in (SC, 1024, 10**6, 10**9):
                    cc = [F(float(x)).limit_denominator(den) for x in c]
                    if realises(P.tolist() if hasattr(P, "tolist") else P, m, cc, mode)[0]: cert[m] = cc; ok = True; break
            if not ok: bad.append((m, delta, st))
            if verbose: print("milp", m, delta, st, ok, flush=True)
    else: bad = [(m, None, None) for m in miss]
    return cert, bad

def verify_certificate(P, cert, mode="gen"):
    """exact: every one of the 2^n patterns has a verified centre"""
    P = [[int(x) for x in row] for row in P]; n = len(P)
    for m in range(1 << n):
        if mode == "gen" and m in (0, (1 << n) - 1): continue
        if m not in cert: return False, m
        if not realises(P, m, cert[m], mode)[0]: return False, m
    return True, None
