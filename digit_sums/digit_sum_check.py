"""Checks for the digit-sum identity and bounds, k <= N (default 10^6).  S(k) = sum_{i<k} s_2(i).
 (R)  recursion m(k) = floor(k/2) + m(floor(k/2)) + m(ceil(k/2)), m(0)=m(1)=0, equals S(k)          [exact ints]
 (B)  bit counts: k/2 - 2^(b-1) <= N_b(k) <= k/2 for b < a, N_a(k) = k - 2^a  (a = floor(log2 k))       [exact ints, k <= 4096]
 (L') 2 S(k) >= a k + 2k - 3*2^a + 1                                                                  [exact ints]
 (U)  S(k) <= (k/2) log2 k        <=>  4^S(k) <= k^k                                                  [exact big ints, k <= KBIG]
 (L)  S(k) >= (k/2) log2 k - k/2 + 1/2  <=>  2^(2S(k)+k-1) >= k^k                                     [exact big ints, k <= KBIG]
 (U),(L) for all k <= N with 40-digit decimal logarithms (decimal.ln is correctly rounded); the comparison is accepted
 only if the slack exceeds 1e-25, except at the provable equality cases (k = 2^a for (U); k = 1 for (L)), which are
 decided by the exact integer identity S(2^a) = a 2^(a-1).
 usage: digit_sum_check.py [N [KBIG]]      (defaults 1000000 3000)"""
import sys
from decimal import Decimal, getcontext
if len(sys.argv) > 3 or not all(a.isdigit() for a in sys.argv[1:]): sys.exit('usage: digit_sum_check.py [N [KBIG]]      (defaults 1000000 3000)')
N = int(sys.argv[1]) if len(sys.argv) > 1 else 10**6
KBIG = int(sys.argv[2]) if len(sys.argv) > 2 else 3000
S = [0]*(N+1)
for i in range(N): S[i+1] = S[i] + bin(i).count('1')
m = [0]*(N+1)
for k in range(2, N+1): m[k] = k//2 + m[k//2] + m[k-k//2]
assert m == S; print(f'(R) recursion == digit-sum formula for all k <= {N}')
for k in range(1, 4097):
    a = k.bit_length()-1
    for b in range(a+2):
        Nb = sum(1 for i in range(k) if i >> b & 1) if k <= 600 else (k >> (b+1) << b) + max(0, (k & ((1 << (b+1))-1)) - (1 << b))
        if b < a: assert 2*k - (2 << b) <= 4*Nb <= 2*k    # k/2 - 2^(b-1) <= N_b <= k/2, times 4
        elif b == a: assert Nb == k - (1 << a)
        else: assert Nb == 0
print('(B) bit-count bounds: all k <= 4096 (brute-force count for k <= 600, block formula above)')
for k in range(1, N+1):
    a = k.bit_length()-1
    assert 2*S[k] >= a*k + 2*k - 3*(1 << a) + 1
    if k & (k-1) == 0: assert 2*S[k] == a*k
print(f"(L') 2S(k) >= a k + 2k - 3*2^a + 1 and S(2^a) = a 2^(a-1): all k <= {N}")
for k in range(1, KBIG+1):
    kk = k**k
    assert 4**S[k] <= kk and (1 << (2*S[k]+k-1)) >= kk
print(f'(U),(L) exact big-integer form: all k <= {KBIG}')
getcontext().prec = 40; ln2 = Decimal(2).ln(); tol = Decimal('1e-25'); half = Decimal(1)/2
minU = None; minL = None; maxc = None
for k in range(1, N+1):
    lg = Decimal(k).ln()/ln2; f = Decimal(k)/2*lg
    sU = f - S[k]; sL = S[k] - (f - Decimal(k)/2 + half)
    if k & (k-1) == 0: assert abs(sU) < tol                  # equality (exact identity checked above)
    else:
        assert sU > tol
        if minU is None or sU < minU[0]: minU = (sU, k)
    if k == 1: assert abs(sL) < tol
    else:
        assert sL > tol
        if minL is None or sL < minL[0]: minL = (sL, k)
    c = (f - S[k])/k
    if maxc is None or c > maxc[0]: maxc = (c, k)
print(f'(U) S(k) <= (k/2)log2 k for all k <= {N}; min slack over non-powers of 2: {float(minU[0]):.6f} at k={minU[1]}')
print(f'(L) S(k) >= (k/2)log2 k - k/2 + 1/2 for all k <= {N}; min slack over k >= 2: {float(minL[0]):.6f} at k={minL[1]}')
print(f'    best possible constant on this range: max_k ((k/2)log2 k - S(k))/k = {float(maxc[0]):.6f} at k={maxc[1]}  (1 - log2(3)/2 = 0.207519)')
