"""m(k) recursion vs sum of binary digit sums; asymptotic constants (exact ints + float logs); table of the bounds.
In the output, "paper_lo" and "paper_up" are the lower and upper bounds of arXiv:2611.13337, "new" is d + 1 + m(d-2).
usage: mk_check.py      (no arguments)"""
import sys, math, functools
if len(sys.argv) != 1: sys.exit('usage: mk_check.py      (no arguments)')
@functools.lru_cache(None)
def m(k): return 0 if k < 2 else k//2 + m(k//2) + m(k-k//2)
N = 1 << 16
S = [0]*(N+1)
for i in range(N): S[i+1] = S[i] + bin(i).count('1')
assert all(m(k) == S[k] for k in range(N+1)); print('m(k) == sum_{i<k} s_2(i) for all k <=', N)
bad = [k for k in range(2, N+1) if 2*m(k) < k*int(math.log2(k))]
print('k <= 2^16 with m(k) < (k/2) floor(log2 k): count', len(bad), 'first', bad[:12])
worst = min(((m(k) - k/2*math.log2(k))/k, k) for k in range(2, N+1)); best = max(((m(k) - k/2*math.log2(k))/k, k) for k in range(2, N+1))
print('min_k (m(k) - (k/2)log2 k)/k =', worst, ' ; 0.5*log2(3)-1 =', 0.5*math.log2(3)-1, '; max =', best)
print('m(k) >= (k/2)(log2 k - 1) violations:', sum(1 for k in range(2, N+1) if m(k) < k/2*(math.log2(k)-1)))
print('m(k) >= (k/4) log2 k violations:', sum(1 for k in range(2, N+1) if m(k) < k/4*math.log2(k)))
print('table d: lower d+1+m(d-2) vs paper lower 5*floor(d/3) vs paper upper 4(d+1)log2(4(d+1)):')
for d in list(range(1, 21)) + [34, 66, 130, 258, 1026]:
    lo = d+1+m(d-2) if d >= 2 else 2
    print(f'  d={d:5d} new={lo:6d} paper_lo={5*(d//3):6d} paper_up={max(4*(d+1)*math.log2(4*(d+1)),110):9.1f}  new/(d log2 d)={lo/(d*math.log2(d)) if d>1 else 0:.3f}')
first = next(d for d in range(3, 2000) if all(dd+1+m(dd-2) > 5*(dd//3) for dd in range(d, 2000)))
print('new bound > 5 floor(d/3) for all d >=', first, '; d where new <= paper_lo:', [d for d in range(2, 60) if d+1+m(d-2) <= 5*(d//3)])
