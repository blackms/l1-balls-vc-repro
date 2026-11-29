# Sampling check of the butterfly family for k too large for brute force: for random bit vectors b in {0,1}^m build the permutation
# tau(b) prescribed by the recursion and evaluate all m tests exactly (Python integers): the test vector must equal b.
# usage: butterfly_sample.py k samples [--seed S]      (default seed 7)
import sys, random, argparse
from butterfly import build


def perm_from_bits(bits, k, m):
    tau = [None] * k; ctr = [0]

    def rec(members, levels):                      # members[i] = the coordinate of block i lying in this level range
        kk = len(levels)
        if kk == 1:
            tau[members[0]] = levels[0]; return
        k1 = kk // 2; lower, upper = [], []; idx = []
        for i in range(k1):
            idx.append(ctr[0]); ctr[0] += 1
        for i in range(k1):
            a, b = members[2 * i], members[2 * i + 1]
            if bits[idx[i]]:
                upper.append(a); lower.append(b)
            else:
                upper.append(b); lower.append(a)
        upper += members[2 * k1:]
        rec(lower, levels[:k1]); rec(upper, levels[k1:])

    rec(list(range(k)), list(range(k)))
    assert ctr[0] == m
    return tau


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description="Sampled exact check of the butterfly family of tests.")
    ap.add_argument("k", type=int); ap.add_argument("samples", type=int)
    ap.add_argument("--seed", type=int, default=7, help="seed of the random bit vectors (default 7)")
    args = ap.parse_args()
    k = args.k; N = args.samples; h, tests = build(k); m = len(tests); rnd = random.Random(args.seed)
    bad = 0
    for _ in range(N):
        bits = [rnd.randrange(2) for _ in range(m)]; tau = perm_from_bits(bits, k, m)
        assert sorted(tau) == list(range(k))
        for i, (Q, th) in enumerate(tests):
            dfc = sum(max(Q[j] - h[tau[j]], 0) for j in range(k)); assert dfc != th
            if (dfc < th) != bool(bits[i]):
                bad += 1
    print("k=%d m=%d : %d random bit vectors, mismatching test values: %d" % (k, m, N, bad))
