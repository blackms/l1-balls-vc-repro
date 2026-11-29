# m(k) = sum_{i<k} s_2(i): recursion, and the bounds (k/2)log2 k - k/2 + 1/2 <= m(k) <= (k/2) log2 k
# in exact integer form  4^m(k) <= k^k <= 2^(2 m(k) + k - 1)  (equality on the left iff k = 2^a; on the right iff k = 1, 2).
# Also McIlroy's extremal recurrence G(n) = max_{1<=i<=n/2} [i + G(i) + G(n-i)] (abstract of SIAM J. Comput. 3 (1974) 255):
# checked against m for n <= 2000, with the maximum attained at i = floor(n/2).
# usage: digitsum_exact.py [N]      (default 6000)
import sys
if len(sys.argv) > 2 or not all(a.isdigit() for a in sys.argv[1:]): sys.exit('usage: digitsum_exact.py [N]      (default 6000)')
N = int(sys.argv[1]) if len(sys.argv) > 1 else 6000
m = [0, 0]
for k in range(2, N + 1):
    m.append(k // 2 + m[k // 2] + m[k - k // 2])
S = 0
for k in range(0, N + 1):
    assert m[k] == S, k
    S += bin(k).count('1')
eqU = []; eqL = []
for k in range(1, N + 1):
    kk = k ** k
    lo = 4 ** m[k]; hi = 2 ** (2 * m[k] + k - 1)
    assert lo <= kk <= hi, k
    if lo == kk: eqU.append(k)
    if hi == kk: eqL.append(k)
assert all(k & (k - 1) == 0 for k in eqU) and eqU == [2 ** a for a in range(len(eqU))]
print(f'recursion = digit sum, and 4^m(k) <= k^k <= 2^(2m(k)+k-1) for all 1 <= k <= {N} (exact integers);')
print(f'  equality in m(k) <= (k/2)log2 k exactly at k = {eqU}; equality in the lower bound exactly at k = {eqL}')
print('  m(0..16) =', m[:17])
print('  false inequality m(k) >= (k/2)floor(log2 k): first failures', [k for k in range(2, 40) if 2 * m[k] < k * (k.bit_length() - 1)][:6])
G = [0, 0]
arg_ok = True
for n in range(2, 2001):
    best = max(i + G[i] + G[n - i] for i in range(1, n // 2 + 1))
    G.append(best)
    if (n // 2) + G[n // 2] + G[n - n // 2] != best: arg_ok = False
assert G == m[:2001] and arg_ok
print('extremal recurrence G(n) = max_{1<=i<=n/2}[i + G(i) + G(n-i)], G(1)=0: equals m(n) for n <= 2000, maximum attained at i = floor(n/2)')
print('OK')
