# Construction-agnostic check on random subsets: MILP search for a ball + exact rational verification.
# mode "printed": the printed parametrisation (built by milp_lib.build_points); mode "alt": the points (field P only) of
# data/alt_parametrisation/lift_k{k}.json. "NOT FOUND ... infeasible" lines are reported and are never a proof: on the
# 23-point set of R^10 (alt, k = 8, seed 8) two of 200 subsets get a false "infeasible" (see README.md and resolve_masks.py).
# usage: sample_milp.py printed|alt k N --seed S [--budget SECONDS]
import sys, os, time, json, random, argparse
from fractions import Fraction
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from milp_lib import build_points, ShatterMILP, exact_check
ap = argparse.ArgumentParser(description="MILP search + exact verification on N random subsets.")
ap.add_argument("mode", choices=["printed", "alt"]); ap.add_argument("k", type=int); ap.add_argument("N", type=int)
ap.add_argument("--seed", type=int, required=True, help="seed of the random subsets")
ap.add_argument("--budget", type=float, default=1e9, help="wall-clock budget in seconds (stop early, report what was done)")
args = ap.parse_args()
mode, k, N, seed, budget = args.mode, args.k, args.N, args.seed, args.budget
if mode == "printed":
    ch, ex, _ = build_points(k); P = ch + ex; eta = 1.001 / (2 * k + 6)
else:  # the stored set of the alternative parametrisation, field P only
    P = [tuple(int(x) for x in p) for p in json.load(open(os.path.join(HERE, os.pardir, "data", "alt_parametrisation", f"lift_k{k}.json")))["P"]]
    eta = 0.25
n = len(P); S = ShatterMILP(P); rnd = random.Random(seed); t0 = time.time(); ok = 0; bad = []; minh = None; done = 0
for it in range(N):
    if time.time() - t0 > budget: break
    mask = rnd.getrandbits(n)
    st, c, r = S.solve(mask, eta, time_limit=120)
    done += 1
    if st != "feasible":
        bad.append((mask, st)); print("NOT FOUND", mask, st, flush=True); continue
    h, cq, rq = exact_check(P, mask, c, denom=10 ** 8)
    if h <= 0: bad.append((mask, "exact_fail")); continue
    ok += 1; minh = h if minh is None else min(minh, h)
print(f"SAMPLE {mode} k={k} n={n} d={len(P[0])}: {ok}/{done} random subsets exact-verified; bad {bad}; min half-gap {float(minh):.5f}; {time.time()-t0:.0f}s")
