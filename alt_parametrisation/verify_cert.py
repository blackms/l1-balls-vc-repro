# Independent exact verifier (fractions only; no import of the search code).
# usage: verify_cert.py file.jsonl [...]   -- each file's last line with "final": true carries P, mode, t_param, cert {mask: centre}.
import sys, json
from fractions import Fraction as F
def l1(a, b): return sum(abs(x - y) for x, y in zip(a, b))
def check(rec):
    P = [[F(v) for v in row] for row in rec["P"]]; n = len(P); d = len(P[0]); mode = rec["mode"]; t = F(rec.get("t_param", 0))
    cert = {int(k): [F(s) for s in v] for k, v in rec["cert"].items()}
    assert len({tuple(p) for p in P}) == n
    minmargin = None
    for m in range(1 << n):
        inn = [i for i in range(n) if m >> i & 1]; out = [i for i in range(n) if not m >> i & 1]
        if mode == "gen":
            if not inn:                      # empty set: a ball of radius 1/2 around a far point
                c = [max(p[j] for p in P) + 1 for j in range(d)]; r = F(1, 2)
            elif not out:                    # full set
                c = P[0]; r = max(l1(c, p) for p in P) + 1
            else:
                if m not in cert: return False, "missing mask %d" % m
                c = cert[m]; din = max(l1(c, P[i]) for i in inn); dout = min(l1(c, P[i]) for i in out)
                if not din < dout: return False, "mask %d fails" % m
                r = (din + dout) / 2
        else:
            if m not in cert: return False, "missing mask %d" % m
            c = cert[m]; r = sum(abs(x) for x in c) + t
        if not r > 0: return False, "mask %d radius" % m
        for i in range(n):
            dist = l1(c, P[i])
            if (i in inn and not dist < r) or (i in out and not dist > r): return False, "mask %d point %d" % (m, i)
            mg = abs(dist - r); minmargin = mg if minmargin is None else min(minmargin, mg)
    return True, "all %d subsets realised; d=%d n=%d mode=%s t=%s; min |dist - r| = %s" % (1 << n, d, n, mode, t, minmargin)
if len(sys.argv) < 2 or not all(__import__("os").path.isfile(a) for a in sys.argv[1:]): sys.exit("usage: verify_cert.py file.jsonl [...]")
for fn in sys.argv[1:]:
    rec = None
    for line in open(fn):
        line = line.strip()
        if line.startswith("{"):
            try: o = json.loads(line)
            except Exception: continue
            if o.get("final") or o.get("cert"): rec = o
    if rec is None or not rec.get("cert"): print(fn, ": no certificate"); continue
    print(fn.split("/")[-1], ":", *check(rec))
