# Self-test of the three sphere counters (exact in C, fast in C, Fractions in Python) on random configurations.
# usage: test_sph.py [--seed S]      (default seed 1)
import numpy as np, time, sys, argparse
from sphlib import *
ap = argparse.ArgumentParser(description="Self-test of the sphere counters on random configurations.")
ap.add_argument("--seed", type=int, default=1, help="seed of the random configurations (default 1)")
rng = np.random.default_rng(ap.parse_args().seed)
bad = 0
for d in (2, 3, 4):
    hist = {}
    for t in range({2: 300, 3: 200, 4: 25}[d]):
        P = rand_config(d, 50 if t % 2 else 1000, rng)
        e, ns = exact_count(P); f = fast_count(P); p, _ = py_count(P.tolist())
        if not (e == f == p): bad += 1; print("MISMATCH", d, e, f, p, P.tolist())
        hist[e] = hist.get(e, 0) + 1
    print(d, "hist", dict(sorted(hist.items())), "mismatches so far", bad)
for d in (5, 6, 7):
    P = rand_config(d, 1000, rng)
    t0 = time.time(); f = fast_count(P); t1 = time.time(); e, ns = exact_count(P); t2 = time.time()
    print(d, "fast", f, round(t1 - t0, 3), "s  exact", e, "sing", ns, round(t2 - t1, 3), "s")
