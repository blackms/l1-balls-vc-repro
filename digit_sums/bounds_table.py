# The table of bounds, computed with 50-digit decimal arithmetic (correctly rounded ln).
# In the output: "Theorem 1" = the main theorem, "Cor. 3" = the bootstrap upper bound, "source" = arXiv:2611.13337.
# Columns: Theorem 1 (d+1+m(d-2)); best certified lower bound; source 5*floor(d/3); embedding floor((3*2^(d-1)+1)/2);
# Corollary 3 as stated (constant 6.45) and with the exact constant log2(32e); source max{4(d+1)log2(4(d+1)), 110}.
# Rounding: "value" = rounded to one decimal (half-even on the 50-digit value); "floor" = integer part (valid as a
# bound because the VC dimension is an integer).
# usage: bounds_table.py      (no arguments)
import sys
if len(sys.argv) != 1: sys.exit('usage: bounds_table.py      (no arguments)')
from decimal import Decimal as D, getcontext, ROUND_HALF_EVEN, ROUND_FLOOR
getcontext().prec = 50
LN2 = D(2).ln()
def log2(x): return D(x).ln() / LN2
def m(k): return sum(bin(i).count('1') for i in range(k))
def r1(x): return x.quantize(D('0.1'), rounding=ROUND_HALF_EVEN)
def fl(x): return int(x.to_integral_value(rounding=ROUND_FLOOR))
E = D(1).exp()
C_exact = log2(32 * E)
print('log2(32e) =', C_exact.quantize(D('0.0000001')), ' (< 6.45)')
cert = {1: 2, 2: 3, 3: 6, 4: 8, 5: 9}
def row(d):
    thm = d + 1 + m(d - 2) if d >= 3 else None
    low = max(cert.get(d, 0), thm or 0)
    src_low = 5 * (d // 3)
    emb = (3 * 2 ** (d - 1) + 1) // 2 if d <= 40 else None
    src = max(4 * (d + 1) * log2(4 * (d + 1)), D(110))
    c3 = (d + 1) * (log2(d + 1) + 2 * log2(log2(4 * d + 4)) + D('6.45')) if d >= 5 else None
    c3e = (d + 1) * (log2(d + 1) + 2 * log2(log2(4 * d + 4)) + C_exact) if d >= 5 else None
    best = min(x for x in (emb, fl(c3) if c3 is not None else None, fl(src)) if x is not None)
    return dict(d=d, thm=thm, low=low, src_low=src_low, emb=emb, c3=c3, c3e=c3e, src=src, best=best)
print('| d | Theorem 1 | best lower bound | source 5*floor(d/3) | embedding | Cor. 3 value | Cor. 3 floor | Cor. 3 with log2(32e), floor | source value | source floor | best upper bound |')
for d in list(range(1, 13)) + [18, 34, 66, 130, 258, 1026]:
    R = row(d)
    f = lambda x: '-' if x is None else str(x)
    print(f"| {d} | {f(R['thm'])} | {R['low']} | {R['src_low']} | {f(R['emb']) if d <= 12 else (f(R['emb']) if R['emb'] and R['emb'] < 10**7 else '>10^7')} | "
          f"{'-' if R['c3'] is None else r1(R['c3'])} | {'-' if R['c3'] is None else fl(R['c3'])} | {'-' if R['c3e'] is None else fl(R['c3e'])} | "
          f"{r1(R['src'])} | {fl(R['src'])} | {R['best']} |")
# d = 6..10 without and with the bootstrap bound
print('d=6..10, min(embedding, source floor):', [min((3 * 2 ** (d - 1) + 1) // 2, fl(row(d)['src'])) for d in range(6, 11)])
print('d=6..10, min(embedding, Cor. 3 floor, source floor):', [row(d)['best'] for d in range(6, 11)])
print('first d with Cor.3 floor < embedding:', next(d for d in range(5, 40) if fl(row(d)['c3']) < (3 * 2 ** (d - 1) + 1) // 2))
print('Cor.3 < source for all 5 <= d <= 5000:', all(row(d)['c3'] < row(d)['src'] for d in range(5, 5001)))
# ratios
for d in (5, 6, 8, 10, 18, 34, 66, 130, 258, 1026):
    R = row(d); den = d * log2(d)
    print(f"d={d}: Thm1/(d log2 d) = {(D(R['thm'])/den).quantize(D('0.001'))}, Cor3/(d log2 d) = {(R['c3']/den).quantize(D('0.01'))}, Cor.3 = {r1(R['c3'])}, source = {r1(R['src'])}")
# two-sided statement of Corollary 2: ((d-2)/2)log2(d-2) + d/2 + 5/2 <= d+1+m(d-2) <= d+1+((d-2)/2)log2(d-2)
ok = all(((D(d - 2) / 2) * log2(d - 2) + D(d) / 2 + D(5) / 2) <= d + 1 + m(d - 2) <= d + 1 + (D(d - 2) / 2) * log2(d - 2) + D('1e-30') for d in range(3, 3000))
print('explicit lower/upper form of d+1+m(d-2) for 3 <= d < 3000:', ok)
print('Theorem 1 > 5*floor(d/3) for all 4 <= d < 3000:', all(d + 1 + m(d - 2) > 5 * (d // 3) for d in range(4, 3000)), '; d=3:', 3 + 1 + m(1), 'vs', 5)
print('OK')
