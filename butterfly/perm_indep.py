# m(k): largest m such that m "deficit" tests  f_i(tau) = [ sum_j (q_ij - h(tau(j)))_+ < theta_i ]  (equivalently l1-balls
# sum_j |h(tau(j)) - q_ij| < R_i) take all 2^m joint values over the k! vertices tau of the permutohedron of h = (0,1,...,k-1).
# If such tests exist, then VC(l1 balls in R^{k+2}) >= k + 3 + m  (chain with k! equal-radius spheres centred at the permutohedron vertices).
# Search: integer data (q on half-integers scaled by 2, theta integer) so that everything is exact; hill-climb on #distinct patterns.
# usage: perm_indep.py k m seconds --seed S      (heuristic search with a wall-clock budget: not deterministic)
import sys, time, json, itertools, argparse, numpy as np
ap = argparse.ArgumentParser(description="Hill-climbing search for m independent deficit tests on S_k (h = 0..k-1).")
ap.add_argument("k", type=int); ap.add_argument("m", type=int); ap.add_argument("seconds", type=float)
ap.add_argument("--seed", type=int, required=True, help="seed of the search")
args = ap.parse_args()
k = args.k; m = args.m; budget = args.seconds; seed = args.seed
rng = np.random.default_rng(seed)
V = 2 * np.array(list(itertools.permutations(range(k))), dtype=np.int64)        # 2 * h(tau(j)), shape (k!, k)
pw = (1 << np.arange(m)).astype(np.int64)
def score(Q, TH):
    D = np.maximum(Q[None, :, :] - V[:, None, :], 0).sum(axis=2)                # (k!, m) deficits (times 2), integers
    if (D == TH[None, :]).any(): return -1                                        # forbid ties: strict tests only
    return len(np.unique((D < TH[None, :]) @ pw))
def rand():
    Q = 2 * rng.integers(-1, k + 1, size=(m, k)) + 1                              # odd numbers: q strictly between levels
    TH = 2 * rng.integers(0, 2 * k, size=m) + 1 + 0 * Q[:, 0]
    return Q, TH
best = 0; t0 = time.time(); bestQ = None
while time.time() - t0 < budget and best < (1 << m):
    Q, TH = rand(); c = score(Q, TH); stall = 0
    while stall < 3000 and time.time() - t0 < budget and c < (1 << m):
        Q2, TH2 = Q.copy(), TH.copy(); r = rng.integers(4); i = rng.integers(m)
        if r == 0: Q2[i, rng.integers(k)] = 2 * rng.integers(-1, k + 1) + 1
        elif r == 1: Q2[i, rng.integers(k)] += 2 * rng.choice([-1, 1])
        elif r == 2: TH2[i] = max(1, TH2[i] + 2 * rng.integers(-2, 3))
        else: Q2[i] = 2 * rng.integers(-1, k + 1, size=k) + 1; TH2[i] = 2 * rng.integers(0, 2 * k) + 1
        c2 = score(Q2, TH2)
        if c2 >= c:
            stall = 0 if c2 > c else stall + 1; Q, TH, c = Q2, TH2, c2
        else: stall += 1
        if c > best: best = c; bestQ = (Q.copy(), TH.copy())
print(json.dumps({"k": k, "m": m, "kfact": len(V), "best_patterns": int(best), "target": 1 << m, "onto": bool(best == (1 << m)), "seconds": round(time.time() - t0, 1),
                  "Q_times2": bestQ[0].tolist(), "theta_times2": bestQ[1].tolist()}))
