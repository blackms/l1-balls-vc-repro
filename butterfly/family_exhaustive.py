"""Butterfly family of butterfly.py, exhaustive over ALL bit vectors for k = 2..K (incl. k not a power of 2):
tau(bits) from butterfly_sample.perm_from_bits, all m tests evaluated with exact ints; the test vector must equal the
bits, and |deficit - theta| >= 6.
usage: family_exhaustive.py K"""
import sys, itertools
sys.dont_write_bytecode = True
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from butterfly import build
from butterfly_sample import perm_from_bits
if len(sys.argv) != 2 or not sys.argv[1].isdigit(): sys.exit('usage: family_exhaustive.py K      (checks k = 2..K; K = 11 takes about 10 s)')
for k in range(2, int(sys.argv[1])+1):
    h, tests = build(k); m = len(tests); mg = None; taus = set()
    for bits in itertools.product((0, 1), repeat=m):
        tau = perm_from_bits(list(bits), k, m); assert sorted(tau) == list(range(k)); taus.add(tuple(tau))
        for i, (Q, th) in enumerate(tests):
            dfc = sum(max(Q[j]-h[tau[j]], 0) for j in range(k))
            assert (dfc < th) == bool(bits[i]); g = abs(dfc-th); mg = g if mg is None else min(mg, g)
    assert len(taus) == 2**m
    print(f'k={k} m={m}: all {2**m} bit vectors -> distinct permutations, test vector == bits; min |deficit - theta| = {mg} (=> |dist - R| >= {4*mg})', flush=True)
