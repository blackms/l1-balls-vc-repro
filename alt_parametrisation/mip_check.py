"""Structure-agnostic check: for a point set P and target T decide
'exists (c,r): ||p-c||_1 <= r (p in T), > r (p not in T)' by MILP (HiGHS, search only),
then re-verify the returned ball EXACTLY (Fractions) from the definition.
Uses only the field P of data/alt_parametrisation/lift_k{k}.json.
A MILP answer 'infeasible' (or any unresolved subset) is reported, never used as a proof of anything.
usage: mip_check.py k WHAT [--seed S] [--nproc N] [--budget SECONDS] [--out FILE.json]
       WHAT = all | range:A:B | N (N random subsets drawn with the seed; duplicates are removed)"""
import sys, os, random, time, json, argparse
from fractions import Fraction as F
from multiprocessing import Pool
import numpy as np, highspy
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, 'theorem'))
from load_P import load_P

INF = highspy.kHighsInf
DMAX = 4.0

def solve(P, T):
    n = len(P); d = len(P[0])
    lo = [min(p[j] for p in P) for j in range(d)]; hi = [max(p[j] for p in P) for j in range(d)]
    pad = [hi[j]-lo[j]+10 for j in range(d)]
    clo = [lo[j]-pad[j] for j in range(d)]; chi = [hi[j]+pad[j] for j in range(d)]
    M = [2.0*(chi[j]-clo[j]) for j in range(d)]
    ins = [i for i in range(n) if i in T]; outs = [i for i in range(n) if i not in T]
    h = highspy.Highs(); h.setOptionValue('output_flag', False); h.setOptionValue('threads', 1)
    h.setOptionValue('primal_feasibility_tolerance', 1e-9); h.setOptionValue('mip_feasibility_tolerance', 1e-9)
    h.setOptionValue('time_limit', 300.0)
    cols = []  # (lb, ub, cost, is_int)
    def var(lb, ub, cost=0.0, integer=False):
        cols.append((lb, ub, cost, integer)); return len(cols)-1
    c = [var(clo[j], chi[j]) for j in range(d)]
    r = var(0.0, INF); dl = var(0.0, DMAX, 1.0)
    rows = []  # (lb, ub, {col:coef})
    for i in ins:
        us = []
        for j in range(d):
            u = var(0.0, INF); us.append(u)
            rows.append((-P[i][j], INF, {u: 1.0, c[j]: -1.0}))   # u >= c - p
            rows.append((P[i][j], INF, {u: 1.0, c[j]: 1.0}))     # u >= p - c
        row = {u: 1.0 for u in us}; row[r] = -1.0; row[dl] = 1.0
        rows.append((-INF, 0.0, row))
    z = {}
    for j in range(d):
        vals = sorted(set(P[i][j] for i in outs))
        for v in vals: z[(j, v)] = var(0.0, 1.0, 0.0, True)
        for a, b in zip(vals, vals[1:]):
            rows.append((0.0, INF, {z[(j, a)]: 1.0, z[(j, b)]: -1.0}))
    for i in outs:
        ws = []
        for j in range(d):
            w = var(-INF, M[j]); ws.append(w); zz = z[(j, P[i][j])]
            rows.append((-INF, -P[i][j]+M[j], {w: 1.0, c[j]: -1.0, zz: M[j]}))  # w <= c-p+M(1-z)
            rows.append((-INF, P[i][j], {w: 1.0, c[j]: 1.0, zz: -M[j]}))        # w <= p-c+Mz
        row = {w: 1.0 for w in ws}; row[r] = -1.0; row[dl] = -1.0
        rows.append((0.0, INF, row))
    nc = len(cols)
    h.addVars(nc, np.array([x[0] for x in cols]), np.array([x[1] for x in cols]))
    h.changeColsCost(nc, np.arange(nc, dtype=np.int32), np.array([x[2] for x in cols]))
    ints = [i for i, x in enumerate(cols) if x[3]]
    if ints:
        h.changeColsIntegrality(len(ints), np.array(ints, dtype=np.int32),
                                np.array([highspy.HighsVarType.kInteger]*len(ints)))
    starts = []; idx = []; val = []
    for (_, _, row) in rows:
        starts.append(len(idx))
        for kk, vv in row.items(): idx.append(kk); val.append(vv)
    h.addRows(len(rows), np.array([x[0] for x in rows]), np.array([x[1] for x in rows]), len(idx),
              np.array(starts, dtype=np.int32), np.array(idx, dtype=np.int32), np.array(val, dtype=np.float64))
    h.changeObjectiveSense(highspy.ObjSense.kMaximize)
    h.run()
    st = h.modelStatusToString(h.getModelStatus())
    sol = h.getSolution().col_value
    if not sol: return st, None
    return st, [sol[x] for x in c]

def exact_check(P, T, cf, den=64):
    """round the centre to multiples of 1/den and decide exactly; returns exact margin or None"""
    d = len(P[0])
    c = [F(round(x*den), den) for x in cf]
    dist = [sum(abs(c[j]-p[j]) for j in range(d)) for p in P]
    din = [dist[i] for i in range(len(P)) if i in T]; dout = [dist[i] for i in range(len(P)) if i not in T]
    mx = max(din) if din else F(0); mn = min(dout) if dout else mx+2
    if mx < mn:
        r = (mx+mn)/2
        assert r > 0 and all((dist[i] < r) == (i in T) and dist[i] != r for i in range(len(P)))
        return (mn-mx)/2
    return None

def job(args):
    P, mask = args
    T = {i for i in range(len(P)) if mask >> i & 1}
    st, cf = solve(P, T)
    if cf is None: return mask, st, None
    for den in (64, 4096, 2**20):
        m = exact_check(P, T, cf, den)
        if m is not None: return mask, st, float(m)
    return mask, st, None

if __name__ == '__main__':
    ap = argparse.ArgumentParser(description="MILP search for balls + exact re-verification, on the points of lift_k{k}.json.")
    ap.add_argument('k', type=int); ap.add_argument('what', help='all | range:A:B | number of random subsets')
    ap.add_argument('--seed', type=int, default=0, help='seed of the random subsets (default 0)')
    ap.add_argument('--nproc', type=int, default=1, help='worker processes (default 1)')
    ap.add_argument('--budget', type=float, default=1e9, help='wall-clock budget in seconds: stop early, report what was done')
    ap.add_argument('--out', default=None, help='write a JSON summary to this file')
    args = ap.parse_args()
    if not (args.what == 'all' or args.what.isdigit() or (args.what.startswith('range:') and len(args.what.split(':')) == 3)):
        ap.error('WHAT must be all, range:A:B or a number of random subsets')
    k = args.k; what = args.what; seed = args.seed; nproc = args.nproc; budget = args.budget
    P = load_P(k); n = len(P)
    if what == 'all': masks = list(range(2**n))
    elif what.startswith('range:'):
        a, b = what.split(':')[1:]; masks = list(range(int(a), min(int(b), 2**n)))
    else:
        rnd = random.Random(seed); masks = sorted({rnd.getrandbits(n) for _ in range(int(what))})
    t0 = time.time(); ok = 0; bad = []; mmin = None
    with Pool(nproc) as pool:
        for t, (mask, st, m) in enumerate(pool.imap_unordered(job, [(P, mk) for mk in masks], chunksize=1 if what not in ('all',) and not what.startswith('range') else 8)):
            if m is None: bad.append((mask, st))
            else:
                ok += 1; mmin = m if mmin is None else min(mmin, m)
            if time.time()-t0 > budget:
                masks = masks[:0] + [None]*(t+1); break
            if (t+1) % 500 == 0: print(f'  ... {t+1}/{len(masks)} ok={ok} bad={len(bad)} {time.time()-t0:.0f}s', flush=True)
    print(f'k={k} n={n} d={k+2}: subsets tried {len(masks)} ({what}, seed {seed}); exact-verified balls {ok}; '
          f'unresolved {len(bad)}; min exact margin {mmin}; {time.time()-t0:.0f}s')
    if bad: print('UNRESOLVED', bad[:50])
    if args.out:
        json.dump({'k': k, 'tried': len(masks), 'ok': ok, 'bad': bad, 'min_margin': mmin}, open(args.out, 'w'))
