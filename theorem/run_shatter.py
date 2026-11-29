# Construction-agnostic check of the printed parametrisation: for every subset (bitmask lo..hi-1) a MILP searches a ball,
# which is then verified in exact rationals. "NOT FOUND" lines are reported and are never a proof of anything.
# usage: run_shatter.py k [lo_mask [hi_mask]]
import sys, os, time, json
from fractions import Fraction
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from milp_lib import build_points, ShatterMILP, exact_check, m_of

if not 2 <= len(sys.argv) <= 4 or not all(a.isdigit() for a in sys.argv[1:]):
    sys.exit("usage: run_shatter.py k [lo_mask [hi_mask]]      (all subsets with bitmask in lo_mask..hi_mask-1; default: all 2^n)")
k = int(sys.argv[1])
lo_mask = int(sys.argv[2]) if len(sys.argv) > 2 else 0
hi_mask = int(sys.argv[3]) if len(sys.argv) > 3 else None
chain, extras, tests = build_points(k)
P = chain + extras
n, d = len(P), len(P[0])
assert len(set(P)) == n == k + 3 + m_of(k) and d == k + 2
eps = Fraction(1, 2 * k + 6)
S = ShatterMILP(P)
if hi_mask is None:
    hi_mask = 1 << n
t0 = time.time()
nfeas = 0; bad = []; minh = None; ncells = 1
for v in S.vals:
    ncells *= len(v) - 1
print(f"k={k} d={d} n={n} cells={ncells} M={S.M} masks {lo_mask}..{hi_mask}", flush=True)
for mask in range(lo_mask, hi_mask):
    st, c, r = S.solve(mask, float(eps) * (1 + 1e-3))
    if st != "feasible":
        # retry with tiny margin before declaring anything
        st2, c, r = S.solve(mask, 1e-3, time_limit=300)
        if st2 != "feasible":
            bad.append((mask, st, st2)); print("NOT FOUND", mask, st, st2, flush=True); continue
    h, cq, rq = exact_check(P, mask, c, denom=10 ** 8)
    if h <= 0:
        h, cq, rq = exact_check(P, mask, c)
    if h <= 0:
        bad.append((mask, "exact_fail", str(h))); print("EXACT FAIL", mask, h, flush=True); continue
    nfeas += 1
    if minh is None or h < minh:
        minh = h
    if (mask - lo_mask) % 512 == 511:
        print(f"  {mask+1-lo_mask} done, {time.time()-t0:.0f}s, min half-gap {float(minh):.5f}", flush=True)
print(f"RESULT k={k} d={d} n={n}: exact-verified {nfeas}/{hi_mask-lo_mask}; not found {len(bad)}; "
      f"min exact half-gap {minh} (claimed margin {eps}; >= eps: {minh >= eps}); {time.time()-t0:.1f}s")
print("bad:", bad)
