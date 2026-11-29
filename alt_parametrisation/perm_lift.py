# Permutohedron lift:  from (h, Q, theta) with tests [ sum_j (Q_ij - h(tau(j)))_+ < theta_i ] onto {0,1}^m over S_k,
# build n = k + 3 + m points in R^{k+2} and an exact shattering certificate (centres for all 2^n subsets).
# usage: perm_lift.py solution.json out.jsonl
import sys, json, itertools, time
from fractions import Fraction as F
if len(sys.argv) != 3: sys.exit("usage: perm_lift.py solution.json out.jsonl      (solution.json = output of butterfly/butterfly.py)")
sol = json.load(open(sys.argv[1])); h = sol["h"]; Q = sol["Q"]; theta = sol["theta"]; k = len(h); m = len(Q); d = k + 2
g = [2 * x + 4 for x in h]                                   # centre value of a middle coordinate placed at level i = 1..k
om = [g[i + 1] - g[i] for i in range(k - 1)] + [4]           # middle increments omega_i, levels 1..k
A = 10 * k * max(om) + 100                                   # alpha (coordinate d-1) on levels 1..k
# increments Delta[level][coord], levels 0..d-1 ; coords: 0 = "b", 1..k = middle, d-1 = "a"
Delta = [[0] * d for _ in range(d)]
Delta[0] = [10 * (k * g[0] + A) + 1000] + [g[0] - 1] * k + [1]
for i in range(1, k + 1):
    w = om[i - 1]; Delta[i] = [A + (k - 2 * i) * w + 2] + [w] * k + [A]
Delta[d - 1] = [1] + [3] * k + [10 * (3 * k + 1) + 100]
assert all(x > 0 for row in Delta for x in row)
base = [[0] * d]
for i in range(d): base.append([a + b for a, b in zip(base[-1], Delta[i])])
def l1(a, b): return sum(abs(x - y) for x, y in zip(a, b))
def solve(M, b):
    n = len(M); M = [[F(x) for x in r] + [F(y)] for r, y in zip(M, b)]
    for c in range(n):
        p = next(i for i in range(c, n) if M[i][c] != 0); M[c], M[p] = M[p], M[c]
        iv = 1 / M[c][c]; M[c] = [x * iv for x in M[c]]
        for i in range(n):
            if i != c and M[i][c] != 0: f = M[i][c]; M[i] = [x - f * y for x, y in zip(M[i], M[c])]
    return [M[i][n] for i in range(n)]
# spheres: one per permutation tau (tau[j] in 0..k-1 = level-1 of middle coordinate j+1)
spheres = {}
for tau in itertools.permutations(range(k)):
    level = [0] + [t + 1 for t in tau] + [d - 1]
    S = [[1 if i <= level[j] else -1 for j in range(d)] for i in range(d + 1)]
    x = solve([S[i] + [-1] for i in range(d + 1)], [sum(S[i][j] * base[i][j] for j in range(d)) for i in range(d + 1)])
    c, r = x[:d], x[d]
    assert all(l1(c, p) == r for p in base) and r > 0
    assert [c[j + 1] for j in range(k)] == [g[t] for t in tau]           # centres = vertices of the permutohedron of g
    spheres[tau] = (c, r, S)
c0 = next(iter(spheres.values()))[0]; R0 = next(iter(spheres.values()))[1]
assert all(s[1] == R0 for s in spheres.values())                         # all spheres have the same radius
# extra points: middle coordinates 2 Q + 4 ; coordinate d-1 equal to 0 ; coordinate 0 tunes the threshold
extra = []
for i in range(m):
    qm = [2 * x + 4 for x in Q[i]]; q0 = 2 * (2 * theta[i]) - sum(qm)
    assert q0 < c0[0]
    extra.append([q0] + qm + [0])
P = base + extra; n = len(P)
pat = {}
for tau, (c, r, S) in spheres.items():
    dd = [l1(c, q) - r for q in extra]; assert all(x != 0 for x in dd)
    pat.setdefault(sum(1 << i for i in range(m) if dd[i] < 0), tau)
assert len(pat) == 1 << m, "tests are not onto: %d patterns" % len(pat)
cert = {}; t0 = time.time()
for me, tau in pat.items():
    c, r, S = spheres[tau]; Mx = [S[i] + [-1] for i in range(d + 1)]
    cols = [solve(Mx, [1 if a == i else 0 for a in range(d + 1)]) for i in range(d + 1)]   # columns of the inverse
    for mb in range(1 << (d + 1)):
        s = [1 if mb >> i & 1 else -1 for i in range(d + 1)]
        dirv = [-sum(cols[i][a] * s[i] for i in range(d + 1)) for a in range(d + 1)]       # f_i = +eps s_i
        mask = mb | (me << (d + 1)); eps = F(1, 4); ok = False
        while not ok:
            cc = [c[a] + eps * dirv[a] for a in range(d)]; rr = r + eps * dirv[d]
            ok = all(((l1(cc, P[i]) < rr) == bool(mask >> i & 1)) and l1(cc, P[i]) != rr for i in range(n))
            eps /= 4
        cert[mask] = cc
print("k=%d m=%d : %d points in R^%d, %d equal-radius spheres through the %d base points, certificate for all %d subsets built in %.1fs"
      % (k, m, n, d, len(spheres), d + 1, len(cert), time.time() - t0))
json.dump({"final": True, "d": d, "n": n, "mode": "gen", "t_param": 0, "P": P, "cert": {str(a): [str(x) for x in c] for a, c in cert.items()}}, open(sys.argv[2], "w"))
