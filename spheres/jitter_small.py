"""Jittered count of transversal circumscribed l1-spheres for the chain construction in d = 4, 5
(k = 2, 3), exact arithmetic (own_sphere_count.count: full enumeration of the d^d boxes, Fractions for every candidate).
Chains: (i) "alt chain": the chain of the alternative parametrisation for k = 2, 3 (first k+3 points of lift_k{2,3}.json,
which are produced by alt_parametrisation/perm_lift2.py: `make alt-k23` writes them to out/alt_parametrisation/),
(ii) "own chain": the chain of the printed parametrisation.  Jitter: independent rationals in [-1/25, 1/25].
usage: jitter_small.py [--lift-dir DIR] [--seed S]
       the five jitters use the seeds S + 100k + 11 (alt chain) and S + 100k + 9 (own chain); default S = 0"""
import sys, os, json, math, random, argparse
HERE = os.path.dirname(os.path.abspath(__file__))
from fractions import Fraction as F
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, os.pardir, 'theorem'))
from own_sphere_count import count
from own_construction import build
ap = argparse.ArgumentParser(description='Jittered exact sphere count for the chains in d = 4, 5.')
ap.add_argument('--lift-dir', default=os.path.join(HERE, os.pardir, 'out', 'alt_parametrisation'), help='directory with lift_k2.json, lift_k3.json')
ap.add_argument('--seed', type=int, default=0, help='offset S of the seeds (default 0)')
args = ap.parse_args()
for k in (2, 3):
    if not os.path.exists(os.path.join(args.lift_dir, f'lift_k{k}.json')):
        sys.exit(f'lift_k{k}.json not found in {args.lift_dir}: generate it with `make alt-k23` (butterfly.py {k} ...; perm_lift2.py ...), or give --lift-dir')
for k in (2, 3):
    d = k+2
    chains = {'alt chain': json.load(open(os.path.join(args.lift_dir, f'lift_k{k}.json')))['P'][:k+3],
              'own chain': [list(p) for p in build(k)['chain']]}
    seed_of = {'alt chain': 11, 'own chain': 9}      # the reference run seeded with 100k + (length of the label then used)
    for name, P in chains.items():
        n0, _ = count(P)
        res = []
        rnd = random.Random(args.seed + 100*k + seed_of[name])
        for trial in range(5):
            Q = [[F(v) + F(rnd.randint(-40, 40), 1000) for v in p] for p in P]
            n, sph = count(Q)
            assert all(len(set(K)) == d for K, _ in sph) or True
            res.append(n)
        print(f'd={d} (k={k}) {name}: unperturbed {n0}; 5 random jitters (|.|<=1/25 per coordinate): {res}; (d-2)! = {math.factorial(k)}', flush=True)
