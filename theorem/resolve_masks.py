# Exact resolver for given subsets (bitmasks) of the stored set of the alternative parametrisation (field P only): the
# sphere through the chain points for a bijection coordinates <-> steps, search of tau in S_k matching the bits of the
# extra points, perturbation, exact Fractions check. Used for the subsets on which the MILP answers "infeasible" or
# returns a ball that fails the exact check: an explicit exact ball shows that those answers were false negatives.
# usage: resolve_masks.py k mask [mask ...]
import sys, os, json, itertools
from fractions import Fraction as F
if len(sys.argv) < 3 or not all(a.isdigit() for a in sys.argv[1:]): sys.exit("usage: resolve_masks.py k mask [mask ...]")
k = int(sys.argv[1]); masks = [int(x) for x in sys.argv[2:]]
P = [tuple(int(x) for x in p) for p in json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, "data", "alt_parametrisation", f"lift_k{k}.json")))["P"]]
d = k + 2; n = len(P); chain = P[:d + 1]; ext = P[d + 1:]
assert all(chain[j][i] < chain[j + 1][i] for j in range(d) for i in range(d))
def sphere(s):   # s[i] = step of coordinate i
    c = [None] * d
    for i in range(d):
        l = s[i]; acc = chain[l][i] + chain[l + 1][i]
        for i2 in range(d):
            if i2 != i:
                D = chain[l + 1][i2] - chain[l][i2]
                acc += D if s[i2] < l else -D
        c[i] = F(acc, 2)
        if not chain[l][i] < c[i] < chain[l + 1][i]: return None
    return c
def dist(c, p): return sum(abs(c[i] - p[i]) for i in range(d))
for mask in masks:
    want_ext = [(mask >> (d + 1 + a)) & 1 for a in range(len(ext))]
    want_ch = [(mask >> j) & 1 for j in range(d + 1)]
    found = False
    for tau in itertools.permutations(range(1, k + 1)):
        s = (0,) + tau + (k + 1,)
        c = sphere(s)
        if c is None: continue
        r = dist(c, chain[0])
        if [1 if dist(c, q) < r else 0 for q in ext] != want_ext: continue
        eps = F(1, 4); w = [-eps if b else eps for b in want_ch]
        cc = list(c); inv = {s[i]: i for i in range(d)}
        for l in range(d):
            cc[inv[l]] += (w[l] - w[l + 1]) / 2
        rr = sum(cc[i] - chain[0][i] for i in range(d)) - w[0]
        got = sum((1 << a) for a, p in enumerate(P) if dist(cc, p) <= rr)
        marg = min(abs(dist(cc, p) - rr) for p in P)
        print(f"mask {mask}: explicit ball found, realised mask == target: {got == mask}, exact min margin {marg}, r={rr}, centre={[str(x) for x in cc]}")
        found = got == mask
        break
    if not found: print(f"mask {mask}: NOT resolved")
