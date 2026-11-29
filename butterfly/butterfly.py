# Butterfly family of deficit tests on S_k:  f(tau) = [ sum_j (Q_j - h(tau(j)))_+ < theta ],  h_s = 8 * 3^s  (s = 0..k-1 = level of a coordinate).
# Recursion on (blocks, level range): split the range into a lower part L1 (floor) and an upper part L2 (ceil), pair the blocks;
# for each pair (B, B') one test with demand y on all coordinates of B (off = -1 elsewhere): true iff B's member in the range lies in L2.
# Number of tests:  m(k) = floor(k/2) + m(floor(k/2)) + m(ceil(k/2))   ( = (k/2) log2 k for k a power of two ).
# usage: butterfly.py k out.json      (also checks, for k <= 9, by brute force over all k! permutations that the tests are onto {0,1}^m)
import sys, json, itertools
def build(k):
    h = [8 * 3 ** s for s in range(k)]
    tests = []          # (Q vector, theta)
    def rec(blocks, levels):
        kk = len(levels)
        if kk <= 1: return
        k1 = kk // 2; L1, L2 = levels[:k1], levels[k1:]
        Hlow = sum(h[s] for s in range(levels[0]))                     # total supply below the range
        hmid, hnext = h[L1[-1]], h[L2[0]]
        y = hmid + 3 * (hnext - hmid) // 4 + 1                          # odd, hmid + Hlow < y < hnext
        assert hmid + Hlow < y < hnext and y % 2 == 1
        lower, upper = [], []
        for i in range(k1):
            (B, nB), (B2, nB2) = blocks[2 * i], blocks[2 * i + 1]
            Q = [-1] * k
            for j in B: Q[j] = y
            delta = y - hmid - Hlow; theta = nB * y + delta // 2
            if theta % 2 == 0: theta += 1
            assert nB * y < theta < nB * y + delta
            tests.append((Q, theta))
            lower.append((B + B2, nB + nB2)); upper.append((B + B2, nB + nB2 + 1))
        for blk in blocks[2 * k1:]: upper.append(blk)                   # leftover block (k odd): its member stays in the upper part
        rec(lower, L1); rec(upper, L2)
    rec([([j], 0) for j in range(k)], list(range(k)))
    return h, tests
if __name__ == "__main__":
    if len(sys.argv) != 3 or not sys.argv[1].isdigit() or int(sys.argv[1]) < 1:
        sys.exit("usage: butterfly.py k out.json      (k >= 1; writes the tests h, Q, theta to out.json)")
    k = int(sys.argv[1]); h, tests = build(k); m = len(tests)
    print("k=%d  m=%d  log2(k!)=%.2f" % (k, m, sum(__import__('math').log2(i) for i in range(1, k + 1))))
    if k <= 9:
        pats = set()
        for tau in itertools.permutations(range(k)):
            bits = 0
            for i, (Q, th) in enumerate(tests):
                dfc = sum(max(Q[j] - h[tau[j]], 0) for j in range(k)); assert dfc != th
                if dfc < th: bits |= 1 << i
            pats.add(bits)
        print("   brute force over %d permutations: %d distinct patterns (target %d) -> onto: %s" % (len(list(itertools.permutations(range(min(k,1))))) and __import__('math').factorial(k), len(pats), 1 << m, len(pats) == 1 << m))
    json.dump({"h": h, "Q": [t[0] for t in tests], "theta": [t[1] for t in tests]}, open(sys.argv[2], "w"))
