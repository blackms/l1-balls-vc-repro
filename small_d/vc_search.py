# Search for n points in Z^d shattered by l1-balls (heuristic, wall-clock budget: not deterministic).
# usage: vc_search.py d n mode seconds --seed S [--R R] [--init init.json]
#   mode: gen | pt0 | ptp (t=+1 scaled: t = R/4) | ptm (t = -R/4)
import sys, time, json, math, argparse, numpy as np
from fractions import Fraction as F
from vclib import *
ap = argparse.ArgumentParser(description="Search for n points of Z^d shattered by l1-balls; writes JSON lines to stdout.")
ap.add_argument("d", type=int); ap.add_argument("n", type=int); ap.add_argument("mode", choices=["gen", "pt0", "ptp", "ptm"])
ap.add_argument("seconds", type=float); ap.add_argument("--seed", type=int, required=True, help="seed of the search")
ap.add_argument("--R", type=int, default=30, help="coordinate range (default 30)"); ap.add_argument("--init", default=None, help="JSON file with a starting configuration P")
args = ap.parse_args()
d = args.d; n = args.n; ms = args.mode; budget = args.seconds; seed = args.seed
R = args.R
mode = "gen" if ms == "gen" else ("pt", {"pt0": 0, "ptp": max(1, R // 4), "ptm": -max(1, R // 4)}[ms])
rng = np.random.default_rng(seed)
def score(P, heavy=False):
    f = Finder(P, mode, rng)
    if (2 * n + 1) ** d > 300000 and not heavy:
        f.boxsample(2)
        if f.count() < f.target(): f.walk(rounds=2, per=2)
    else: f.run(rounds=6 if heavy else 2, s=20 if heavy else 4)
    return f.count(), f
def distinct(P): return all(len(set(P[:, j].tolist())) == n for j in range(d)) and (mode == "gen" or (P != 0).all())
def rand():
    while True:
        P = rng.integers(-R, R + 1, size=(n, d))
        if distinct(P): return P
def move(P):
    for _ in range(200):
        Q = P.copy(); k = rng.integers(3); i = rng.integers(n); j = rng.integers(d)
        if k == 0: Q[i, j] = rng.integers(-R, R + 1)
        elif k == 1: Q[i, j] += rng.integers(-3, 4)
        else: Q[i] += rng.integers(-2, 3, size=d)
        if distinct(Q) and np.abs(Q).max() <= R: return Q
    return P
t0 = time.time(); best = -1; found = None; tgt = None; restarts = 0; milp_calls = 0
P0 = np.array(json.loads(open(args.init).read())["P"]) if args.init else None
while time.time() - t0 < budget and found is None:
    P = P0.copy() if (P0 is not None and restarts == 0) else rand(); restarts += 1
    c, f = score(P); tgt = f.target(); stall = 0; tried = set()
    while stall < 1500 and time.time() - t0 < budget:
        Q = move(P); cq, fq = score(Q)
        if cq >= c:
            stall = 0 if cq > c else stall + 1
            P, c = Q, cq
        else: stall += 1
        if c > best:
            best = c; print(json.dumps({"t": round(time.time() - t0, 1), "best": best, "target": tgt, "P": P.tolist()}), flush=True)
        key = P.tobytes()
        if tgt - c <= max(2, tgt // 12) and key not in tried:
            tried.add(key)
            ch, fh = score(P, heavy=True)
            miss = fh.missing(); okall = True; cert = {m: [F(x, SC) for x in cc] for m, cc in fh.cent.items()}
            for m in miss:
                milp_calls += 1
                cc, delta, st = milp_pattern(P, m, mode, 10.0)
                good = False
                if cc is not None and delta is not None and delta > 1e-7:
                    for den in (SC, 1024, 10**6, 10**9):
                        cf = [F(float(x)).limit_denominator(den) for x in cc]
                        if realises(P.tolist(), m, cf, mode)[0]: cert[m] = cf; good = True; break
                if not good: okall = False; break
            if okall:
                ok, badm = verify_certificate(P.tolist(), cert, mode)
                if ok:
                    found = (P.copy(), cert); break
print(json.dumps({"final": True, "d": d, "n": n, "mode": ms, "t_param": (0 if mode == "gen" else mode[1]), "seconds": round(time.time() - t0, 1), "restarts": restarts,
                  "milp_calls": milp_calls, "best_heuristic_count": best, "target": tgt, "shattered": found is not None,
                  "P": None if found is None else found[0].tolist(),
                  "cert": None if found is None else {str(m): [str(x) for x in c] for m, c in sorted(found[1].items())}}), flush=True)
