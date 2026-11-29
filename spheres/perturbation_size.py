"""Perturbation size: is 1/(2d) (instead of 1/(2d+2)) still enough? random + corner perturbations of sup-size < 1/(2d) of the
chain of the main theorem, full box enumeration (functions of chain_spheres_all_boxes.py).
usage: perturbation_size.py OUT.log [--seed S]      (seed default 77; the lines are printed and also written to OUT.log)"""
import sys, os, random, argparse
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as F
from math import factorial
from chain_spheres_all_boxes import count_spheres, thm_chain
ap = argparse.ArgumentParser(description="Sphere counts under perturbations of sup-size < 1/(2d).")
ap.add_argument("out"); ap.add_argument("--seed", type=int, default=77, help="seed (default 77)")
ARGS = ap.parse_args()
rng = random.Random(ARGS.seed)
out = open(ARGS.out, "w")
for d, trials in ((3, 400), (4, 60), (5, 3)):
    base = thm_chain(d - 2); eta = F(1, 2 * d); res = {}
    for t in range(trials):
        if t % 2:
            P = [[x + eta * F(999, 1000) * rng.choice((-1, 1)) for x in p] for p in base]
        else:
            P = [[x + eta * F(rng.randint(-999, 999), 1000) for x in p] for p in base]
        assert all(P[j][i] < P[j + 1][i] for j in range(d) for i in range(d))
        n = count_spheres(P); res[n] = res.get(n, 0) + 1
    s = f"d={d}: {trials} perturbations of sup-size < 1/(2d)={eta} (random + corners), all (d+2)^d boxes: counts {res}; (d-2)!={factorial(d-2)}"
    print(s); out.write(s + "\n")
out.close()
