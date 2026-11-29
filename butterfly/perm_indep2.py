# m(k): largest m such that m deficit tests f_i(tau) = [ sum_j (q_ij - h(tau(j)))_+ < theta_i ] take all 2^m joint values over tau in S_k
# (h increasing; equivalently l1-balls sum_j |h(tau(j)) - q_ij| < R_i over the vertices of the permutohedron of h).
# Annealing over (h, q, theta) with exact integer data (h even, q odd, theta odd => no ties are possible? ties are checked anyway).
# usage: perm_indep2.py k m seconds --seed S [--init init.json]      (heuristic search with a wall-clock budget: not deterministic)
import sys, time, json, math, itertools, argparse, numpy as np
ap = argparse.ArgumentParser(description="Annealing over (h, Q, theta) for m independent deficit tests on S_k.")
ap.add_argument("k", type=int); ap.add_argument("m", type=int); ap.add_argument("seconds", type=float)
ap.add_argument("--seed", type=int, required=True, help="seed of the search")
ap.add_argument("--init", default=None, help="JSON file with h, Q, theta to start from")
args = ap.parse_args()
k = args.k; m = args.m; budget = args.seconds; seed = args.seed
rng = np.random.default_rng(seed)
PERM = np.array(list(itertools.permutations(range(k))), dtype=np.int64)
pw = (1 << np.arange(m)).astype(np.int64); HM = 6 * k
def score(H, Q, TH):
    V = H[PERM]                                                                 # (k!, k): supply of coordinate j is h(tau(j))
    D = np.maximum(Q[None, :, :] - V[:, None, :], 0).sum(axis=2)
    if (D == TH[None, :]).any(): return -1
    return len(np.unique((D < TH[None, :]) @ pw))
def rand():
    H = np.sort(rng.choice(np.arange(0, HM, 2), size=k, replace=False)).astype(np.int64)
    Q = 2 * rng.integers(-1, HM // 2 + 1, size=(m, k)) + 1
    TH = 2 * rng.integers(0, HM, size=m) + 1
    return H, Q, TH
def move(H, Q, TH):
    H, Q, TH = H.copy(), Q.copy(), TH.copy(); r = rng.integers(6); i = rng.integers(m)
    if r == 0: Q[i, rng.integers(k)] = 2 * rng.integers(-1, HM // 2 + 1) + 1
    elif r == 1: Q[i, rng.integers(k)] += 2 * rng.choice([-2, -1, 1, 2])
    elif r == 2: TH[i] = max(1, TH[i] + 2 * rng.integers(-3, 4))
    elif r == 3:
        a = rng.integers(k); v = H[a] + 2 * rng.choice([-1, 1])
        if 0 <= v < HM and v not in H: H[a] = v; H.sort()
    elif r == 4:
        a, b = rng.integers(k, size=2); Q[i, a], Q[i, b] = Q[i, b], Q[i, a]
    else: Q[i, rng.integers(k)] = -1                                              # switch a coordinate off for this test
    return H, Q, TH
best = 0; bestS = None; t0 = time.time(); init = json.load(open(args.init)) if args.init else None
while time.time() - t0 < budget and best < (1 << m):
    if init is not None:
        H = np.array(init["h"], dtype=np.int64); Q = np.array(init["Q"], dtype=np.int64); TH = np.array(init["theta"], dtype=np.int64)
        while len(Q) < m: Q = np.vstack([Q, 2 * rng.integers(-1, HM // 2 + 1, size=(1, k)) + 1]); TH = np.append(TH, 2 * rng.integers(0, HM) + 1)
    else: H, Q, TH = rand()
    c = score(H, Q, TH); T = 2.0; stall = 0
    while stall < 20000 and time.time() - t0 < budget and c < (1 << m):
        H2, Q2, TH2 = move(H, Q, TH); c2 = score(H2, Q2, TH2)
        if c2 >= c or (c2 > 0 and rng.random() < math.exp((c2 - c) / T)):
            stall = 0 if c2 > c else stall + 1; H, Q, TH, c = H2, Q2, TH2, c2
        else: stall += 1
        T = max(0.15, T * 0.9997)
        if c > best:
            best = c; bestS = (H.copy(), Q.copy(), TH.copy())
            print(json.dumps({"t": round(time.time() - t0, 1), "best": int(best), "target": 1 << m}), flush=True)
print(json.dumps({"final": True, "k": k, "m": m, "kfact": len(PERM), "best_patterns": int(best), "target": 1 << m, "onto": bool(best == (1 << m)),
                  "seconds": round(time.time() - t0, 1), "h": bestS[0].tolist(), "Q": bestS[1].tolist(), "theta": bestS[2].tolist()}), flush=True)
