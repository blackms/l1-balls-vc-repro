"""Parameter choices of the alternative parametrisation for general k (imports butterfly/butterfly.py):
 explicit sufficient conditions on the chain and on the extra points, checked with exact integers for k = 2..K.
 Also: actual magnitudes entering verify_local.py's int64 arithmetic for lift_k8.
 usage: params_check.py K"""
import sys, os, json, math
HERE = os.path.dirname(os.path.abspath(__file__))
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.join(HERE, os.pardir, 'butterfly'))
from butterfly import build
from fractions import Fraction as F
if len(sys.argv) != 2 or not sys.argv[1].isdigit(): sys.exit('usage: params_check.py K      (checks k = 2..K; K = 150 in the reference run)')
K = int(sys.argv[1]); worst_margin = None; worst_ratio = 0
def mrec(k): return 0 if k < 2 else k//2 + mrec(k//2) + mrec(k-k//2)
for k in range(2, K+1):
    h, tests = build(k)                      # asserts hmid + Hlow < y < hnext, nB*y < theta < nB*y + delta inside
    assert len(tests) == mrec(k)
    g = [2*x+4 for x in h]; om = [g[i+1]-g[i] for i in range(k-1)] + [4]
    A = 10*k*max(om) + 100; beta0 = 10*(k*g[0]+A) + 1000; alpha = 10*(3*k+1) + 100
    # explicit conditions on the chain
    assert g[0] > 1 and all(w > 1 for w in om)                       # chain increasing in the middle, 0 < 1 < omega_i
    assert all(A + (k-2*i)*om[i-1] + 2 > 0 for i in range(1, k+1))   # chain increasing in coordinate 0
    assert beta0 > k*(g[0]-1) + 1                                    # level 0: weighted median is coordinate 0
    assert alpha > 3*k + 1                                           # level k+1: weighted median is coordinate k+1
    c_b = F(beta0 - k*(g[0]-1) - 1, 2)
    for Q, th in tests:
        q0 = 4*th - sum(2*x+4 for x in Q)
        assert q0 < c_b                                              # hidden hypothesis of the deficit form
        worst_ratio = max(worst_ratio, F(q0, 1)/c_b)
        assert all((x == -1) or (x % 2 == 1 and x not in h) for x in Q)
print(f'alt parameters: Lemma B/C explicit conditions hold for every k in 2..{K} (max q0/c_b = {float(worst_ratio):.4f})')
J = json.load(open(os.path.join(HERE, os.pardir, 'data', 'alt_parametrisation', 'lift_k8.json')))
P = J['P']; E = J['entries']; mx = max(abs(v) for p in P for v in p)
dens = set()
for e in E:
    for v in e['centre'] + [e['radius'], e['eps']]: dens.add(F(v).denominator)
print('lift_k8: max |P| =', mx, '; denominators in entries:', sorted(dens), '; Sc <= 2*8*8 = 128 ; max |P|*Sc*(d+2) <=', mx*128*12, '< 2^63 =', 2**63, '->', mx*128*12 < 2**62)
