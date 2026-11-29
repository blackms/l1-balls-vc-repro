# Annealing search for d+1 integer points in R^d with many circumscribed l1-spheres.
# (heuristic, wall-clock budget: not deterministic)
# usage: search_sph.py d seconds --seed S [--R R] [--init init.json]
import sys, time, json, math, argparse, numpy as np
from sphlib import *
ap = argparse.ArgumentParser(description="Annealing search for d+1 integer points of R^d with many circumscribed l1-spheres; JSON lines to stdout.")
ap.add_argument("d", type=int); ap.add_argument("seconds", type=float); ap.add_argument("--seed", type=int, required=True, help="seed of the search")
ap.add_argument("--R", type=int, default=1000, help="coordinate range (default 1000)"); ap.add_argument("--init", default=None, help="JSON file with a starting configuration P")
args = ap.parse_args()
d = args.d; budget = args.seconds; seed = args.seed; R = args.R
rng = np.random.default_rng(seed); n = d + 1
def move(P):
    Q = P.copy(); kind = rng.integers(4)
    for _ in range(100):
        i = rng.integers(n); j = rng.integers(d)
        if kind == 0: v = int(rng.integers(-R, R + 1))                       # resample entry
        elif kind == 1: v = int(Q[i, j] + rng.integers(-R // 20 - 1, R // 20 + 2))   # small shift
        elif kind == 2:                                                      # swap two entries of a column (pure reordering)
            k = rng.integers(n)
            if k == i: continue
            Q[i, j], Q[k, j] = Q[k, j], Q[i, j]; return Q
        else:                                                                # move just past a neighbour in the ordering
            k = rng.integers(n)
            if k == i: continue
            v = int(Q[k, j] + rng.choice([-1, 1]) * rng.integers(1, 4))
        if abs(v) <= R and v not in Q[:, j]: Q[i, j] = v; return Q
    return Q
INIT = np.array(json.load(open(args.init))['P'], dtype=np.int64) if args.init else None
if INIT is not None: R = int(np.abs(INIT).max() * 1.2) + 10
t0 = time.time(); best = -1; bestP = None; hist = {}; evals = 0
while time.time() - t0 < budget:
    P = INIT.copy() if INIT is not None else rand_config(d, R, rng); c = fast_count(P); evals += 1; hist[c] = hist.get(c, 0) + 1
    T = 1.0 if INIT is None else 0.3; stall = 0
    while stall < 400 * d and time.time() - t0 < budget:
        Q = move(P); cq = fast_count(Q); evals += 1
        if cq >= c or rng.random() < math.exp((cq - c) / T):
            if cq > c: stall = 0
            else: stall += 1
            P, c = Q, cq
        else: stall += 1
        T = max(0.05, T * 0.999)
        if c > best:
            best, bestP = c, P.copy()
            print(json.dumps({"d": d, "seed": seed, "t": round(time.time() - t0, 1), "evals": evals, "best_fast": best, "P": bestP.tolist()}), flush=True)
e, ns = exact_count(bestP)
print(json.dumps({"d": d, "seed": seed, "final": True, "evals": evals, "best_fast": best, "exact": e, "singular_boxes": ns, "random_start_hist": dict(sorted(hist.items())), "P": bestP.tolist()}), flush=True)
