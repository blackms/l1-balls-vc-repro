"""Chains: the maximum (d-2)! ("Lemma C" in the comments) and the stability of the spheres under perturbations of size
eta = 1/(2d+2) ("Prop4(b)" in the output).  Second program for these statements; it imports nothing ("Theorem-1 chain" =
the chain of the main theorem).
Counts transversal circumscribed l1-spheres of d+1 points of R^d by enumerating ALL (d+2)^d boxes:
box K in {0..d+1}^d, K_i = number of points whose i-th coordinate is below c_i.
In a box, |c_i - p_j[i]| = sig^j_i (c_i - p_j[i]); solve sig^j.c - r = sig^j.p_j  (j=0..d) exactly.
Sphere accepted iff matrix non-singular (exact integer determinant), centre strictly inside the open box,
r>0, and the d+1 l1-distances, recomputed from the definition, are equal.
No use is made of the lemma in the enumeration; the lemma's predictions are compared afterwards.
usage: chain_spheres_all_boxes.py OUT.log [--seed S]      (seed default 4242; the lines are printed and also written to OUT.log;
       several minutes)
"""
import sys, random, argparse
from fractions import Fraction as F
from itertools import product, permutations
from math import factorial

def det_int(M):
    # Bareiss, integer matrix
    n = len(M); A = [row[:] for row in M]; sign = 1; prev = 1
    for k in range(n - 1):
        if A[k][k] == 0:
            sw = next((i for i in range(k + 1, n) if A[i][k] != 0), None)
            if sw is None:
                return 0
            A[k], A[sw] = A[sw], A[k]; sign = -sign
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                A[i][j] = (A[i][j] * A[k][k] - A[i][k] * A[k][j]) // prev
        prev = A[k][k]
    return sign * A[n - 1][n - 1]

def solve(M, b):
    n = len(M)
    A = [[F(x) for x in row] + [F(bb)] for row, bb in zip(M, b)]
    for c in range(n):
        pv = next(i for i in range(c, n) if A[i][c] != 0)
        A[c], A[pv] = A[pv], A[c]
        inv = 1 / A[c][c]
        A[c] = [x * inv for x in A[c]]
        for i in range(n):
            if i != c and A[i][c] != 0:
                f = A[i][c]
                A[i] = [x - f * y for x, y in zip(A[i], A[c])]
    return [A[i][n] for i in range(n)]

def count_spheres(P, want_detail=False):
    """P: list of d+1 points (Fractions) in R^d, all coordinates in each direction distinct."""
    d = len(P[0]); n = len(P); assert n == d + 1
    order = []   # rank of point j in coordinate i
    svals = []
    for i in range(d):
        vals = sorted(p[i] for p in P)
        assert len(set(vals)) == n
        svals.append(vals)
        order.append([vals.index(p[i]) for p in P])
    spheres = []; nonsing = 0; nonsing_with_extreme = 0; boxes = 0
    for K in product(range(d + 2), repeat=d):
        boxes += 1
        M = [[(1 if order[i][j] < K[i] else -1) for i in range(d)] + [-1] for j in range(n)]
        if det_int(M) == 0:
            continue
        nonsing += 1
        if any(k in (0, d + 1) for k in K):
            nonsing_with_extreme += 1
        b = [sum(M[j][i] * P[j][i] for i in range(d)) for j in range(n)]
        x = solve(M, b)
        c, r = x[:d], x[d]
        ok = r > 0
        for i in range(d):
            lo = svals[i][K[i] - 1] if K[i] >= 1 else None
            hi = svals[i][K[i]] if K[i] <= d else None
            if lo is not None and not (c[i] > lo): ok = False
            if hi is not None and not (c[i] < hi): ok = False
        if not ok:
            continue
        ds = [sum(abs(ci - pi) for ci, pi in zip(c, p)) for p in P]
        assert all(x == r for x in ds)
        spheres.append((K, tuple(c), r))
    if want_detail:
        return spheres, nonsing, nonsing_with_extreme, boxes
    return len(spheres)

def lemma_prediction(P):
    """Lemma C for a chain: #spheres via the d! bijections + forced coordinates; returns (count, forced0, forcedlast)."""
    d = len(P[0])
    D0 = [P[1][i] - P[0][i] for i in range(d)]
    Dl = [P[d][i] - P[d - 1][i] for i in range(d)]
    f0 = [i for i in range(d) if 2 * D0[i] > sum(D0)]
    fl = [i for i in range(d) if 2 * Dl[i] > sum(Dl)]
    cnt = 0
    for perm in permutations(range(d)):      # perm[j] = i_j
        s = {perm[j]: j for j in range(d)}
        ok = True; c = [None] * d
        for j in range(d):
            ij = perm[j]
            val = P[j][ij] + P[j + 1][ij]
            for i in range(d):
                if s[i] < j: val += P[j + 1][i] - P[j][i]
                elif s[i] > j: val -= P[j + 1][i] - P[j][i]
            c[ij] = val / 2
            if not (P[j][ij] < c[ij] < P[j + 1][ij]):
                ok = False; break
        if ok:
            cnt += 1
    return cnt, f0, fl

def thm_chain(k):
    g = [0] + [3 ** j - 1 for j in range(1, k + 2)] + [3 ** (k + 1)]
    gam = [g[j + 1] - g[j] for j in range(k + 2)]
    a = [4 * k * 3 ** k + 2 * k + 1] + [2 * k * 3 ** k + 2 - (2 * j - k) * gam[j] for j in range(1, k + 1)] + [1]
    b = [1] + [2 * k * 3 ** k] * k + [k + 2]
    return [[F(sum(a[:j]))] + [F(g[j])] * k + [F(sum(b[:j]))] for j in range(k + 3)]

def rand_chain(rng, d, kind):
    den = 997
    steps = []
    for j in range(d):
        st = [F(rng.randint(1, den), den) for _ in range(d)]
        if kind >= 1 and j in (0, d - 1):
            i = rng.randrange(d)
            st[i] = sum(st) + F(rng.randint(1, den), den)      # dominant coordinate in first/last step
        if kind == 2 and 0 < j < d - 1:
            # heavy-tailed steps
            st = [x * rng.choice([1, 1, 3, 10, 30]) for x in st]
        steps.append(st)
    if kind == 3:
        # theorem-like: random levels, equal middle coordinates jittered
        k = d - 2
        base = thm_chain(k)
        return [[x + F(rng.randint(-den, den), den) * F(2, 5) for x in p] for p in base]
    P = [[F(rng.randint(-den, den), den) for _ in range(d)]]
    for st in steps:
        P.append([x + y for x, y in zip(P[-1], st)])
    return P

def main():
    ap = argparse.ArgumentParser(description="Circumscribed l1-spheres of chains over all (d+2)^d boxes; perturbations.")
    ap.add_argument("out"); ap.add_argument("--seed", type=int, default=4242, help="seed (default 4242)")
    args = ap.parse_args()
    out = open(args.out, "w")
    def log(s):
        print(s); out.write(s + "\n"); out.flush()
    rng = random.Random(args.seed)
    nchains = {3: 300, 4: 60, 5: 6}
    for d in (3, 4, 5):
        k = d - 2
        P = thm_chain(k)
        sp, ns, nse, bx = count_spheres(P, True)
        radii = {s[2] for s in sp}
        log(f"d={d} Theorem-1 chain: boxes={bx} nonsingular={ns} (d!={factorial(d)}) nonsingular with some K_i in {{0,d+1}}={nse} "
            f"transversal spheres={len(sp)} ((d-2)!={factorial(d-2)}) radii={sorted(radii)} lemma={lemma_prediction(P)}")
        mx = 0; hist = {}; mism = 0; outside = 0
        for kind in (0, 1, 2, 3):
            for t in range(nchains[d]):
                P = rand_chain(rng, d, kind)
                # chain?
                assert all(P[j][i] < P[j + 1][i] for j in range(d) for i in range(d))
                sp, ns, nse, bx = count_spheres(P, True)
                pred, f0, fl = lemma_prediction(P)
                assert ns == factorial(d) and nse == 0, (ns, nse)
                if len(sp) != pred: mism += 1
                for (K, c, r) in sp:
                    assert sorted(K) == list(range(1, d + 1))
                    # forced coordinates
                    assert len(f0) == 1 and K[f0[0]] == 1 and len(fl) == 1 and K[fl[0]] == d and f0 != fl
                mx = max(mx, len(sp)); hist[(kind, len(sp))] = hist.get((kind, len(sp)), 0) + 1
        log(f"d={d} random rational chains x{nchains[d]} per kind (4 kinds), ALL (d+2)^d boxes each: max spheres={mx} "
            f"bound (d-2)!={factorial(d-2)}; full-enumeration vs lemma mismatches={mism}; histogram (kind,count)->n: {sorted(hist.items())}")
    # hill-climb on the bijection count (cheap), then confirm top with full enumeration (d=4,5)
    for d in (4, 5, 6):
        best = 0; bestP = None
        for restart in range(40 if d < 6 else 8):
            P = rand_chain(rng, d, 1)
            cur = lemma_prediction(P)[0]
            for it in range(150 if d < 6 else 40):
                Q = [row[:] for row in P]
                # perturb one step vector entry (keeps chain)
                j = rng.randrange(d); i = rng.randrange(d)
                delta = F(rng.randint(-300, 600), 997)
                stp = Q[j + 1][i] - Q[j][i]
                if stp + delta <= 0: continue
                for jj in range(j + 1, d + 1):
                    Q[jj][i] += delta
                c2 = lemma_prediction(Q)[0]
                if c2 >= cur:
                    P, cur = Q, c2
            if cur > best: best, bestP = cur, P
        full = count_spheres(bestP) if d <= 5 else None
        log(f"d={d} hill-climb over chains (objective: sphere count): best={best} (d-2)!={factorial(d-2)} full-enumeration of best={full}")
    # Prop 4(b): perturbations of the Theorem-1 chain
    for d in (3, 4, 5):
        k = d - 2
        base = thm_chain(k)
        eta = F(1, 2 * d + 2)
        res = []
        trials = {3: 200, 4: 40, 5: 4}[d]
        for t in range(trials):
            if t % 2 == 0:
                P = [[x + eta * F(rng.randint(-999, 999), 1000) for x in p] for p in base]
            else:  # corners
                P = [[x + eta * F(999, 1000) * rng.choice((-1, 1)) for x in p] for p in base]
            res.append(count_spheres(P))
        # worst direction for the last step: raise all non-last coords of p_d by e, lower them at p_{d-1}; move the last coordinates towards each other
        def worst(e):
            P = [row[:] for row in base]
            for i in range(d - 1):
                P[d][i] += e; P[d - 1][i] -= e
            P[d][d - 1] -= e; P[d - 1][d - 1] += e
            return P
        w_in = count_spheres(worst(eta * F(999, 1000)))
        w_mid = count_spheres(worst(F(1, 2 * d) * F(999, 1000)))
        w_out = count_spheres(worst(F(1, 2 * d)))
        log(f"d={d} Prop4(b): eta=1/(2d+2)={eta}; {trials} perturbations of sup-size < eta (random + corners): counts={sorted(set(res))} expected {factorial(d-2)}; "
            f"worst direction at size 0.999*eta: {w_in}; at 0.999/(2d): {w_mid}; at exactly 1/(2d) (still a chain): {w_out}")
    # d=2..4: a non-chain can exceed (d-2)!: sanity that the counter can see more (cross-polytope-like set)
    P = [[F(x) for x in p] for p in [(0, 0, 0), (5, 1, 2), (1, 6, 3), (2, 3, 7)]]
    try:
        log(f"sanity non-chain d=3 {[(int(a),int(b),int(c)) for a,b,c in P]}: spheres={count_spheres(P)}")
    except AssertionError:
        pass
    out.close()

if __name__ == "__main__":
    main()
