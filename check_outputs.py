#!/usr/bin/env python3
"""Compare the outputs produced by `make quick` (or `make full`) in out/ with the reference values.

usage: check_outputs.py [--full] [--out DIR] [--table FILE.md] [--negative-control]

Three kinds of rows:
  numbers   the numbers extracted from the produced file by a regular expression must equal the values hard-coded
            below (the numbers stated in the paper and in README.md) and, where a stored output exists, the same
            extraction applied to the stored output must contain them;
  lines     the produced log, with run times removed, must equal the stored log line by line ("exact") or every one
            of its lines must occur in the stored logs ("subset": the stored log holds more runs than `make` repeats);
  count     a fixed text must occur a fixed number of times (byte comparisons "identical to stored").
Stored outputs are under expected/; those under expected/assembly_run/ were produced with the commands of the
Makefile when the package was assembled (README.md, "Reference outputs").

Exit status: 0 if every row that was run matches and no quick row is missing; 1 otherwise.
--full               rows of the long runs that were not produced count as missing (otherwise: "not run"); the two rows of
                     `make standalone-d10` are compared when their outputs exist and never count as missing
--out DIR            compare DIR instead of out/
--table FILE.md      also write the table as Markdown, with the command lines and times read from the .time files
--negative-control   copy out/ to build/negative_control/out, change one number in one produced file, and check that
                     the comparison then fails; exit status 0 if the altered output is detected, 1 if it is not
"""
import os
import re
import shutil
import sys

ROOT = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.join(ROOT, "expected")


def read(path):
    with open(path, encoding="utf-8", errors="replace") as f:
        return f.read()


def norm_lines(text, only=None):
    """Lines of a log with run times, shell timing lines, progress lines and solver chatter removed."""
    out = []
    for ln in text.splitlines():
        if (not ln.strip() or re.search(r"\d+% cpu .* total$", ln) or re.match(r"^\s+\.\.\. \d+/\d+", ln)
                or re.match(r"^\s+\d+ done, ", ln) or ln.startswith("HighsMipSolverData") or ln.strip() == "DONE"):
            continue
        ln = re.sub(r"\(exact int64 check, [0-9.]+s\)", "(exact int64 check, T)", ln)
        ln = re.sub(r"built in [0-9.]+s", "built in T", ln)
        ln = re.sub(r"\[[0-9.]+s\]", "[T]", ln)
        ln = re.sub(r"[;,]?\s*[0-9]+(\.[0-9]+)?s\s*$", "", ln)
        if only and not re.search(only, ln):
            continue
        out.append(ln.rstrip())
    return out


def found(text, regex):
    return [list(m) if isinstance(m, tuple) else m for m in re.findall(regex, text)]


CHECKS = []


def RX(sec, what, prod, regex, expect, refs=(), tier="quick", grade=""):
    CHECKS.append(dict(kind="numbers", sec=sec, what=what, prod=prod, regex=regex, expect=expect, refs=list(refs), tier=tier, grade=grade))


def LN(sec, what, prod, refs, exact=False, only=None, tier="quick", grade=""):
    CHECKS.append(dict(kind="lines", sec=sec, what=what, prod=prod, refs=list(refs), exact=exact, only=only, tier=tier, grade=grade))


def CNT(sec, what, prod, text, n, tier="quick", grade="byte comparison"):
    CHECKS.append(dict(kind="count", sec=sec, what=what, prod=prod, text=text, n=n, tier=tier, grade=grade))


NSETFILES = 93      # files of data/points (66), data/certificates (21), data/spheres/spheres_d*.list.txt (6)
EXH, SAMP, MILP = "exhaustive, exact", "sampled, exact (seeded)", "MILP search + exact check"
A, AS = "alt_parametrisation/", "assembly_run/"
STAND = r"(\d+) points in R\^(\d+); (\d+) balls checked; subsets certified: (\d+) of (\d+); min \|distance - r\| = (\S+)"
MIP = r"subsets tried (\d+) .*; exact-verified balls (\d+); unresolved (\d+); min exact margin ([0-9.]+)"
SHAT = r"exact-verified (\d+)/(\d+); not found (\d+); .*>= eps: (\w+)\)"


def sets(rows):
    return [[str(v) for v in r] for r in rows]


# ================================================================================================ data
s = "data"
LN(s, "point sets, certificates and sphere lists rebuilt; the four constructing programs agree", "data/export_sets.log",
   [AS + "data/export_sets.log"], exact=True, grade="exact")
CNT(s, "all files of data/points, data/certificates and the sphere lists identical to the rebuilt ones", "data/sets_same.log",
    "identical to stored", NSETFILES)
CNT(s, "data/SHA256SUMS", "data/sha256.log", "data/SHA256SUMS: all files match", 1)

# ================================================================================================ standalone verifier
s = "standalone"
STANDALONE = [  # name, n, d, min |distance - r|     (order of the files of data/certificates/)
    ("alt_d6_n11", 11, 6, "1/8"), ("alt_d7_n13", 13, 7, "1/8"),
    ("printed_d3_n4", 4, 3, "1/8"), ("printed_d4_n6", 6, 4, "1/10"), ("printed_d5_n8", 8, 5, "1/12"), ("printed_d6_n11", 11, 6, "1/14"),
    ("printed_d7_n13", 13, 7, "1/16"),
    ("small_d3_n5_depth0", 5, 3, "3/16"), ("small_d3_n6_first", 6, 3, "11/64"), ("small_d3_n6_second", 6, 3, "146366987889541/1125899906842624"),
    ("small_d3_n6_table_plus_origin", 6, 3, "1/2"), ("small_d4_n7_depth7", 7, 4, "1/32"), ("small_d4_n8", 8, 4, "1/64"), ("small_d5_n9", 9, 5, "1/64"),
    ("superadd_d6_n10_depth0", 10, 6, "3/16"), ("superadd_d6_n11", 11, 6, "146366987889541/1125899906842624"), ("superadd_d6_n11_table", 11, 6, "1/2"),
    ("superadd_d6_n9", 9, 6, "146366987889541/1125899906842624"), ("superadd_d7_n12", 12, 7, "146366987889541/1125899906842624"),
    ("superadd_d7_n12_table", 12, 7, "1/2"), ("superadd_d8_n14_depth7", 14, 8, "1/32")]
RX(s, "every stored point set with its certificate (21 sets: both parametrisations d <= 7, small dimensions, superadditivity instances): "
      "all subsets, from the definition", "standalone/verify_standalone.log", STAND,
   sets([(n, d, 2 ** n, 2 ** n, 2 ** n, g) for _, n, d, g in STANDALONE]), [AS + "standalone/verify_standalone.log"], grade=EXH)
CNT(s, "verdict SHATTERED, 21 sets", "standalone/verify_standalone.log", "SHATTERED: every subset", len(STANDALONE), grade=EXH)
RX(s, "sphere configurations d = 2..7: the listed 1, 4, 12, 30, 96, 306 spheres are transversal circumscribed spheres",
   "standalone/check_sphere_list.log", r"(\d+) points in R\^(\d+): (\d+) pairwise distinct transversal circumscribed l1-spheres verified",
   sets([(3, 2, 1), (4, 3, 4), (5, 4, 12), (6, 5, 30), (7, 6, 96), (8, 7, 306)]), [AS + "standalone/check_sphere_list.log"], grade="exact")
RX(s, "alternative parametrisation d = 6, 7, third path: one centre per subset", "standalone/verify_standalone_alt.log", STAND,
   sets([(11, 6, 2048, 2048, 2048, "1/4"), (13, 7, 8192, 8192, 8192, "1/4")]), [AS + "standalone/verify_standalone_alt.log"], grade=EXH)
for prod, row in (("stream_printed_d8", (16, 8, 65536, 65536, 65536, "1/18")), ("stream_alt_d8", (16, 8, 65536, 65536, 65536, "1/8")),
                  ("stream_printed_d9", (19, 9, 524288, 524288, 524288, "1/20")), ("stream_alt_d9", (19, 9, 524288, 524288, 524288, "1/8"))):
    RX(s, "certificate written to a pipe and checked by verify_standalone.py: %s" % prod[7:], "standalone/%s.log" % prod, STAND, sets([row]),
       tier="full", grade=EXH)
for prod, row in (("stream_printed_d10", (23, 10, 8388608, 8388608, 8388608, "1/22")), ("stream_alt_d10", (23, 10, 8388608, 8388608, 8388608, "1/8"))):
    RX(s, "certificate written to a pipe and checked by verify_standalone.py: %s (make standalone-d10)" % prod[7:], "standalone/%s.log" % prod,
       STAND, sets([row]), tier="d10", grade=EXH)

# ================================================================================================ butterfly family
s = "butterfly"
RX(s, "tests onto {0,1}^m over all k! permutations, k = 2..8", "butterfly/butterfly.log",
   r"brute force over (\d+) permutations: (\d+) distinct patterns \(target (\d+)\) -> onto: (\w+)",
   sets([(2, 2, 2, True), (6, 4, 4, True), (24, 16, 16, True), (120, 32, 32, True), (720, 128, 128, True), (5040, 512, 512, True),
         (40320, 4096, 4096, True)]), [A + "rerun_main.log"], grade=EXH)
LN(s, "butterfly.py k = 2..8: log", "butterfly/butterfly.log", [A + "rerun_main.log"], grade=EXH)
CNT(s, "7 test files identical to the stored ones", "butterfly/butterfly_same.log", "identical to stored", 7)
LN(s, "all bit vectors, k = 2..11: distinct permutations, tests = bits, |deficit - theta| >= 6", "butterfly/family_exhaustive.log",
   ["butterfly/family_exhaustive.log"], exact=True, grade=EXH)
LN(s, "sampler k = 13, 16, 32, 64: 2000 bit vectors each, 0 mismatches", "butterfly/butterfly_sample.log", [A + "rerun_samples.log"],
   tier="full", grade=SAMP)

# ================================================================================================ alternative parametrisation
s = "alt"
LIFT = r"n=(\d+) points in R\^(\d+) ; (\d+) spheres used \(radius (\d+)\) ; all (\d+) subsets realised"
VLOC = r"n=(\d+) points in R\^(\d+), (\d+) spheres, realised subsets (\d+) / (\d+) -> shattered: (\w+) ; Fraction re-checks: (\d+)"
RX(s, "d = 4, 5 (k = 2, 3): constructor, all subsets", A + "k23.log", LIFT, sets([(6, 4, 2, 6022, 64), (8, 5, 4, 24937, 256)]),
   [A + "rerun_k23.log"], grade=EXH)
RX(s, "d = 4, 5: verifier", A + "k23.log", VLOC, sets([(6, 4, 2, 64, 64, True, 502), (8, 5, 4, 256, 256, True, 504)]),
   [A + "rerun_k23.log"], grade=EXH)
CNT(s, "lift_k2.json, lift_k3.json identical to the stored ones", A + "k23.log", "identical to stored", 2)
RX(s, "d = 6..10 (k = 4..8): constructor, all 2^11 .. 2^23 subsets", A + "perm_lift2.log", LIFT,
   sets([(11, 6, 16, 106220, 2048), (13, 7, 32, 436047, 8192), (16, 8, 128, 1718866, 65536), (19, 9, 512, 6551861, 524288),
         (23, 10, 4096, 24316344, 8388608)]), [A + "rerun_main.log"], grade=EXH)
LN(s, "constructor: log", A + "perm_lift2.log", [A + "rerun_main.log"], grade=EXH)
CNT(s, "lift_k4..k8.json identical to the stored ones", A + "lift_same.log", "identical to stored", 5)
RX(s, "d = 6..10: verifier, all subsets + pure-Fraction re-checks", A + "verify_local.log", VLOC,
   sets([(11, 6, 16, 2048, 2048, True, 2016), (13, 7, 32, 8192, 8192, True, 2016), (16, 8, 128, 65536, 65536, True, 2048),
         (19, 9, 512, 524288, 524288, True, 2048), (23, 10, 4096, 8388608, 8388608, True, 4096)]), [A + "rerun_main.log"], grade=EXH)
LN(s, "verifier: log", A + "verify_local.log", [A + "rerun_main.log"], grade=EXH)
RX(s, "third path d = 6, 7: one centre per subset, Fractions-only verifier", A + "third_path.log",
   r"(vc_d\d+_n\d+_permlift)\.jsonl : (\w+) all (\d+) subsets realised; .* min \|dist - r\| = (\S+)",
   sets([("vc_d6_n11_permlift", True, 2048, "1/4"), ("vc_d7_n13_permlift", True, 8192, "1/4")]), [A + "rerun_samples.log"], grade=EXH)
CNT(s, "third path: 2 certificate files identical to the stored ones", A + "third_path.log", "identical to stored", 2)
LN(s, "parameter conditions k = 2..150; int64 guard at k = 8", A + "params_check.log", [A + "params_check.log"], exact=True, grade="exact")
LN(s, "sampler d = 18: 51 points, 3000 random subsets", A + "perm_lift_sample_k16.log", [A + "rerun_samples.log"], tier="full", grade=SAMP)
LN(s, "sampler d = 34: 115 points, 300 random subsets", A + "perm_lift_sample_k32.log", [A + "rerun_samples.log"], tier="full", grade=SAMP)
for prod, exp_, ref in (("mip_k5_range", (200, 200, 0, "1.0"), "mip_k5_range"), ("mip_k4_200", (188, 188, 0, "1.0"), None),
                        ("mip_k4_all", (2048, 2048, 0, "1.0"), "mip_k4_all"), ("mip_k6_sample", (1485, 1485, 0, "1.0"), "mip_k6_sample"),
                        ("mip_k7_sample", (600, 600, 0, "1.0"), "mip_k7_sample"), ("mip_k5_all", (8192, 8192, 0, "1.0"), "mip_k5_all")):
    RX(s, "structure-agnostic MILP, %s: tried / exact-verified / unresolved / min margin" % prod, A + "mip/%s.log" % prod, MIP, sets([exp_]),
       [A + "mip/%s.log" % ref] if ref else [], tier="full", grade=MILP + (", all subsets" if "all" in prod else ""))
RX(s, "structure-agnostic MILP, mip_k8_sample (23 points): exact-verified == tried, unresolved 0 (the stored run stopped at 366 of 400)",
   A + "mip/mip_k8_sample.log", r"subsets tried (\d+) .*; exact-verified balls \1; unresolved (\d+); min exact margin ([0-9.]+)",
   sets([(400, 0, "1.0")]), tier="full", grade=MILP)

# ================================================================================================ the lower bound
s = "theorem"
OWN = r"k=(\d+) d=(\d+) n=(\d+) \(=d\+1\+m\(d-2\), m=(\d+)\): all 2\^\d+=(\d+) subsets realised, exact; min margin (\S+);"
RX(s, "printed parametrisation, d = 3..10: every subset, each exactly once", "theorem/own_construction_exhaustive.log", OWN,
   sets([(1, 3, 4, 0, 16, "1/8"), (2, 4, 6, 1, 64, "1/10"), (3, 5, 8, 2, 256, "1/12"), (4, 6, 11, 4, 2048, "1/14"), (5, 7, 13, 5, 8192, "1/16"),
         (6, 8, 16, 7, 65536, "1/18"), (7, 9, 19, 9, 524288, "1/20"), (8, 10, 23, 12, 8388608, "1/22")]), ["theorem/own_construction.log"], grade=EXH)
LN(s, "printed parametrisation, exhaustive: log", "theorem/own_construction_exhaustive.log", ["theorem/own_construction.log"], grade=EXH)
SEC = r"k=(\d+) d=(\d+) n=(\d+) m\(k\)=(\d+): all 2\^\d+=(\d+) subsets realised, each by one ball; min margin chain (\S+) "
SECROWS = [(1, 3, 4, 0, 16, "1/8"), (2, 4, 6, 1, 64, "1/10"), (3, 5, 8, 2, 256, "1/12"), (4, 6, 11, 4, 2048, "1/14"), (5, 7, 13, 5, 8192, "1/16"),
           (6, 8, 16, 7, 65536, "1/18"), (7, 9, 19, 9, 524288, "1/20"), (8, 10, 23, 12, 8388608, "1/22")]
RX(s, "second exhaustive program, d = 3..9: every subset, each by one ball; worked example k = 2", "theorem/second_exhaustive.log", SEC,
   sets(SECROWS[:7]), ["theorem/second_exhaustive_k8.log"], grade=EXH)
LN(s, "second exhaustive program, d = 3..9: log", "theorem/second_exhaustive.log", ["theorem/second_exhaustive_k8.log"], grade=EXH)
RX(s, "second exhaustive program, d = 3..10 (2^23 subsets)", "theorem/second_exhaustive_k8.log", SEC, sets(SECROWS),
   ["theorem/second_exhaustive_k8.log"], tier="full", grade=EXH)
LN(s, "second exhaustive program, d = 3..10: log", "theorem/second_exhaustive_k8.log", ["theorem/second_exhaustive_k8.log"], exact=True,
   tier="full", grade=EXH)
RX(s, "enumeration from the points alone, d = 6..10: all 2^n subsets, min |dist - r|, permutations used", "theorem/blind_full_exact.log",
   r"k=(\d+) d=(\d+) n=(\d+): ALL 2\^\d+ = (\d+) subsets realised by explicit balls, exact check OK; min \|dist-r\| = (\S+); #tau used (\d+)",
   sets([(4, 6, 11, 2048, "1/2", 16), (5, 7, 13, 8192, "1/2", 32), (6, 8, 16, 65536, "1/2", 128), (7, 9, 19, 524288, "1/2", 512),
         (8, 10, 23, 8388608, "1/2", 4096)]), ["theorem/blind_full_exact.log"], grade=EXH)
LN(s, "enumeration from the points alone: log", "theorem/blind_full_exact.log", ["theorem/blind_full_exact.log"], exact=True, grade=EXH)
LN(s, "structure read from the points: bijections, radii, patterns, margins", "theorem/blind_structure.log", ["theorem/blind_structure.log"],
   exact=True, grade=EXH)
LN(s, "pure-Python-integer re-check, d = 6, 7, 8: all subsets", "theorem/blind_recheck_py.log", ["theorem/blind_recheck_py.log"], grade=EXH)
RX(s, "implementation from the text, d = 3..9: every subset", "theorem/from_text_all.log",
   r"k=(\d+) d=(\d+) n=(\d+) m=(\d+): (\d+) subsets \((\d+) distinct; ALL 2\^n\) realised by closed l1-balls, exact Fractions; min \|dist-r\| = (\S+);",
   sets([(1, 3, 4, 0, 16, 16, "1/8"), (2, 4, 6, 1, 64, 64, "1/10"), (3, 5, 8, 2, 256, 256, "1/12"), (4, 6, 11, 4, 2048, 2048, "1/14"),
         (5, 7, 13, 5, 8192, 8192, "1/16"), (6, 8, 16, 7, 65536, 65536, "1/18"), (7, 9, 19, 9, 524288, 524288, "1/20")]),
   [AS + "theorem/from_text_all.log"], grade=EXH)
LN(s, "implementation from the text: lines d = 8, 9 against the stored log", "theorem/from_text_all.log", ["theorem/from_text.log"],
   only=r"k=[67] ", grade=EXH)
RX(s, "construction-agnostic MILP, d = 4: all 64 subsets exact-verified", "theorem/milp_k2.log", SHAT, sets([(64, 64, 0, True)]),
   ["theorem/milp/shatter_k2.log"], grade=MILP + ", all subsets")
RX(s, "construction-agnostic MILP, d = 5: all 256 subsets exact-verified", "theorem/milp_k3.log", SHAT, sets([(256, 256, 0, True)]),
   ["theorem/milp/shatter_k3.log"], grade=MILP + ", all subsets")
LN(s, "printed parametrisation, samples d = 11 .. 47 (k = 9, 11, 13, 16, 21, 27, 32, 45)", "theorem/own_construction_sampled.log",
   ["theorem/own_construction.log"], tier="full", grade=SAMP)
LN(s, "pure-Python-integer re-check, d = 9, 10: 60000 random balls each", "theorem/blind_recheck_py_sample.log", ["theorem/blind_recheck_py.log"],
   tier="full", grade=SAMP)
LN(s, "implementation from the text, samples d = 10, 13, 18, 34", "theorem/from_text_sample.log", ["theorem/from_text.log"], tier="full", grade=SAMP)
RX(s, "construction-agnostic MILP, d = 6: all 2048 subsets", "theorem/milp_k4.log", SHAT, sets([(2048, 2048, 0, True)]),
   ["theorem/milp/shatter_k4.log"], tier="full", grade=MILP + ", all subsets")
RX(s, "construction-agnostic MILP, d = 7: all 8192 subsets", "theorem/milp_k5.log", SHAT, sets([(8192, 8192, 0, True)]), tier="full",
   grade=MILP + ", all subsets")
SMP = r"(\d+)/(\d+) random subsets exact-verified; bad (\[.*?\]);"
RX(s, "construction-agnostic MILP, d = 8, printed parametrisation: 1000 random subsets", "theorem/milp_sample_printed_k6.log", SMP,
   sets([(1000, 1000, "[]")]), ["theorem/milp/sample_printed_k6.log"], tier="full", grade=MILP + ", sampled (seeded)")
RX(s, "construction-agnostic MILP, 23 points of R^10 (alt): 196 of 200; 2 false 'infeasible', 2 inexact balls (solver-dependent)",
   "theorem/milp_sample_alt_k8.log", SMP,
   sets([(196, 200, "[(4099234, 'exact_fail'), (5234371, 'infeasible'), (7659343, 'infeasible'), (1347843, 'exact_fail')]")]),
   ["theorem/milp/sample_alt_k8.log"], tier="full", grade=MILP + ", sampled (seeded)")
RX(s, "the 4 subsets the MILP did not resolve: explicit exact balls", "theorem/resolve_masks.log",
   r"mask (\d+): explicit ball found, realised mask == target: (\w+), exact min margin (\S+),",
   sets([(4099234, True, "1/4"), (5234371, True, "1/4"), (7659343, True, "1/4"), (1347843, True, "1/4")]), tier="full", grade="exact")

# ================================================================================================ digit sums
s = "digit sums"
LN(s, "identity and bounds for k <= 10^6 (min slacks 0.377444, 0.5; max constant 0.207518 at k = 699051)", "digit_sums/digit_sum_check.log",
   ["digit_sums/digit_sum_check.log"], exact=True, grade=EXH)
LN(s, "recursion = digit sums for k <= 65536; table of the bounds", "digit_sums/mk_check.log", ["digit_sums/mk_check.log"], exact=True,
   grade="exhaustive; float logarithms in the table")

LN(s, "exact integer form 4^m(k) <= k^k <= 2^(2m(k)+k-1) for k <= 6000; equality cases; extremal recurrence", "digit_sums/digitsum_exact.log",
   ["digit_sums/digitsum_exact.log"], exact=True, grade=EXH)
LN(s, "table of bounds (50-digit decimals): main theorem, embedding, bootstrap bound, bounds of arXiv:2611.13337", "digit_sums/bounds_table.log",
   ["digit_sums/bounds_table.log"], exact=True, grade="exact evaluation of closed formulas")

# ================================================================================================ superadditivity
s = "superadditivity"
LN(s, "12 pts R^7 (4096), 9 pts R^6 (512), 14 pts R^8 (16384), 10 pts R^6 (1024), lifting (64), 11 pts R^6 (2048)",
   "superadditivity/superadditivity_check.log", ["superadditivity/superadditivity_check.log"], exact=True, grade=EXH)

# ================================================================================================ small dimensions
s = "small d"
LN(s, "certificates d = 3, 4, 5 and fixed depth: first verifier", "small_d/verify_cert.log", [A + "rerun_samples.log"], grade=EXH)
LN(s, "certificates d = 3, 4, 5 and fixed depth: second verifier", "small_d/own_verify_smalld.log", ["small_d/own_verify_smalld.log"], exact=True,
   grade=EXH)
LN(s, "second 6-point set of R^3: 64/64", "small_d/recheck_cert.log", ["small_d/small_d3.log"], grade=EXH)
RX(s, "product certificate 8 + 1 in R^5 rebuilt: 512 subsets, extra point 16008 e_5", "small_d/product_cert.log",
   r"verified exactly for all (\d+) subsets; extra point (\d+) \* e_5", sets([(512, 16008)]), grade=EXH)
CNT(s, "product certificate identical to the stored one", "small_d/product_cert.log", "identical to stored", 1)
RX(s, "published 5-point table of R^3 at depth 0: 32 patterns, none failing", "small_d/test_vc.log",
   r"paper table \(pointed, t=0\): patterns (\d+) failing exact check: (\[\])", sets([(32, "[]")]), grade=EXH)
RX(s, "published table with margin >= 1: 32/32; table + origin: 64/64 (closed and open)", "small_d/table_plus_origin.log",
   r"(?:at depth 0|closed and open): (\d+) /(\d+)", sets([(32, 32), (64, 64)]), ["small_d/table_plus_origin.log"], grade=EXH)
RX(s, "construction-agnostic MILP on the four small-d sets: 64, 64, 256, 512", "small_d/milp_smalld.log",
   r"(d\d \w+): (\d+)/(\d+) subsets exact-verified; bad \[\]",
   sets([("d3 first", 64, 64), ("d3 second", 64, 64), ("d4 n8", 256, 256), ("d5 n9", 512, 512)]), ["small_d/milp_smalld.log"],
   grade=MILP + ", all subsets")
LN(s, "published tables (32/32 each), table + origin (64/64), certificates d = 4, 5, depth 7, instances 11 / 12 / 14 points",
   "small_d/small_d_checks.log", ["small_d/small_d_checks.log"], exact=True, grade=EXH)
LN(s, "second search for 6 points of R^3 (seed 1) and re-check", "small_d/small_d3.log", ["small_d/small_d3.log"], only=r"SHATTERED|subsets exact OK",
   tier="full", grade="search (seeded) + exact certificate")
CNT(s, "certificate found by the search identical to the stored one", "small_d/small_d3.log", "identical to stored", 1, tier="full")

# ================================================================================================ circumscribed spheres
s = "spheres"
RX(s, "best configurations d = 2..7: exact count (128-bit integers, all (d+2)^d boxes) = Fractions-verified", "spheres/verify_spheres.log",
   r"d=(\d+)  exact count=(\d+)  fractions-verified=(\d+)", sets([(2, 1, 1), (3, 4, 4), (4, 12, 12), (5, 30, 30), (6, 96, 96), (7, 306, 306)]),
   [AS + "spheres/verify_spheres.log"], grade=EXH)
LN(s, "same configurations, second counting program: 1, 4, 12, 30, 96, 306", "spheres/own_sphere_count_table.log",
   ["spheres/own_sphere_count.log"], grade=EXH)
LN(s, "jitter d = 4, 5: 2 and 6 spheres, five jitters, two chains", "spheres/jitter_small.log", ["spheres/own_sphere_count_d45.log"], exact=True,
   grade="exact count; random jitter (seeded)")
RX(s, "co-monotone chains d = 2..8: permutation model, exact box count, Fractions-verified", "spheres/comonotone.log",
   r"d=(\d+)  \(d-2\)!=(\d+)  permutation model=(\d+)  exact box count=(\w+)  fractions-verified spheres=(\d+)",
   sets([(2, 1, 1, 1, 1), (3, 1, 1, 1, 1), (4, 2, 2, 2, 2), (5, 6, 6, 6, 6), (6, 24, 24, 24, 24), (7, 120, 120, 120, 120),
         (8, 720, 720, "None", 720)]), [AS + "spheres/comonotone.log"], grade="exact count; random jitter (seeded)")
RX(s, "self-test of the three counters on random configurations: 0 mismatches", "spheres/test_sph.log", r"mismatches so far (\d+)",
   ["0", "0", "0"], grade=SAMP)
LN(s, "chains: all (d+2)^d boxes = bijection count <= (d-2)!, d = 3, 4, 5; bijection count on random chains d = 3..7",
   "spheres/chain_spheres.log", ["spheres/chain_spheres.log"], exact=True, tier="full", grade="exact count; chains sampled (seeded)")
LN(s, "box restriction, d = 2..5: counts over all (d+2)^d boxes; no non-singular box with K_i in {0, d+1}", "spheres/box_restriction.log",
   ["spheres/box_restriction.log"], exact=True, grade=EXH)
LN(s, "box restriction, d = 6, 7 (96 and 306 spheres)", "spheres/box_restriction_d67.log", ["spheres/box_restriction_d67.log"], exact=True,
   tier="full", grade=EXH)
LN(s, "chains, second program: all boxes, random chains, hill-climb, perturbations of size < 1/(2d+2)", "spheres/chain_spheres_all_boxes.log",
   ["spheres/chain_spheres_all_boxes.log"], exact=True, grade="exact count; chains sampled (seeded)")
LN(s, "perturbations of size < 1/(2d): counts 1, 2, 6 for d = 3, 4, 5", "spheres/perturbation_size.log", ["spheres/perturbation_size.log"],
   exact=True, grade="exact count; perturbations sampled (seeded)")
LN(s, "jitter d = 6, 7, 8: 24, 120, 720 spheres, three jitters each", "spheres/own_sphere_count_jitter.log", ["spheres/own_sphere_count.log"],
   tier="full", grade="exact count; random jitter (seeded)")

# ================================================================================================ fixed radius
s = "fixed radius"
LN(s, "fixed-radius corollary: every subset for d = 3..9; 3000 random subsets for d = 10, 18, 34", "fixed_radius/fixed_radius_exhaustive.log",
   ["fixed_radius/fixed_radius_exhaustive.log"], exact=True, grade=EXH + "; sampled (seeded) for d = 10, 18, 34")
LN(s, "fixed-radius corollary, second program: d = 3..7, every subset; k = 2 instance", "fixed_radius/fixed_radius_second.log",
   ["fixed_radius/fixed_radius_second.log"], exact=True, grade=EXH)
RX(s, "fixed-radius corollary, third program: d = 3..7, all subsets by balls of one radius", "fixed_radius/fixed_radius.log",
   r"k=(\d+) d=(\d+): (\d+) = d \+ m\(d-2\) points, all (\d+) subsets by balls of the single radius (\S+); min margin (\S+)",
   sets([(1, 3, 3, 8, "37/2", "1/8"), (2, 4, 5, 32, "249/2", "1/10"), (3, 5, 7, 128, "1385/2", "1/12"), (4, 6, 10, 1024, "6733/2", "1/14"),
         (5, 7, 12, 4096, "29901/2", "1/16")]), [AS + "fixed_radius/fixed_radius.log"], grade=EXH)


# ---------------------------------------------------------------------------------------------------- evaluation
def evaluate(c, out):
    path = os.path.join(out, c["prod"])
    if not os.path.exists(path):
        return "missing", ""
    text = read(path)
    err = path + ".err"
    if os.path.exists(err) and "Traceback" in read(err):
        return "MISMATCH", "the run left a traceback in %s.err" % c["prod"]
    refs = [read(os.path.join(EXP, r)) for r in c.get("refs", [])]
    if c["kind"] == "count":
        k = text.count(c["text"])
        if "DIFFERS" in text: return "MISMATCH", "a produced file differs from the stored one"
        return ("match", "") if k == c["n"] else ("MISMATCH", "%d occurrences of %r, expected %d" % (k, c["text"], c["n"]))
    if c["kind"] == "numbers":
        got = found(text, c["regex"])
        if got != c["expect"]:
            return "MISMATCH", "produced %s, expected %s" % (str(got)[:160], str(c["expect"])[:160])
        for r, name in zip(refs, c["refs"]):
            stored = found(r, c["regex"])
            if any(g not in stored for g in got):
                return "MISMATCH", "produced values not in the stored output expected/%s" % name
        return "match", ""
    got = norm_lines(text, c["only"])
    if not got:
        return "MISMATCH", "no line to compare"
    if c["exact"]:
        ref = norm_lines(refs[0], c["only"])
        if got != ref:
            bad = next((i for i, (a, b) in enumerate(zip(got, ref)) if a != b), min(len(got), len(ref)))
            return "MISMATCH", "line %d differs from expected/%s: %r" % (bad + 1, c["refs"][0], (got[bad] if bad < len(got) else "<end>")[:120])
        return "match", ""
    pool = set()
    for r in refs: pool.update(norm_lines(r))
    bad = [ln for ln in got if ln not in pool]
    return ("match", "") if not bad else ("MISMATCH", "%d line(s) not in the stored output, first: %r" % (len(bad), bad[0][:120]))


def times(out, prod):
    p = os.path.join(out, prod + ".time")
    if not os.path.exists(p): return "", ""
    rows = [ln.split("\t") for ln in read(p).splitlines() if ln.strip()]
    tot = sum(float(r[0].split()[0]) for r in rows)
    cmds = [r[2] for r in rows if len(r) > 2]
    return "%.1f s" % tot, (cmds[0] + (" (+ %d more)" % (len(cmds) - 1) if len(cmds) > 1 else "")) if cmds else ""


def run(out, full, table=None, quiet=False):
    n = dict(match=0, MISMATCH=0, missing=0, notrun=0); rows = []
    for c in CHECKS:
        st, why = evaluate(c, out)
        if st == "missing" and (c["tier"] == "d10" or (c["tier"] == "full" and not full)): st = "not run"
        n["notrun" if st == "not run" else st] += 1
        rows.append((c, st, why))
        if not quiet:
            print("%-9s %-10s %s%s" % (st, "[" + c["sec"].split(" (")[0] + "]", c["what"], ("\n          -> " + why) if why else ""))
    if table:
        with open(table, "w") as f:
            f.write("| claim | what is compared | produced file (under out/) | kind | grade | status | time | command |\n|---|---|---|---|---|---|---|---|\n")
            for c, st, why in rows:
                t, cmd = times(out, c["prod"])
                f.write("| %s | %s | `%s` | %s | %s | %s | %s | %s |\n" % (c["sec"], c["what"].replace("|", "\\|"), c["prod"], c["kind"], c["grade"], st, t,
                                                                 ("`%s`" % cmd.replace("|", "\\|")) if cmd else ""))
    return n


def main():
    a = sys.argv[1:]; full = "--full" in a; neg = "--negative-control" in a; out = os.path.join(ROOT, "out"); table = None
    rest = [x for x in a if x not in ("--full", "--negative-control")]
    while rest:
        if rest[0] == "--out" and len(rest) > 1: out = os.path.abspath(rest[1]); rest = rest[2:]
        elif rest[0] == "--table" and len(rest) > 1: table = rest[1]; rest = rest[2:]
        else: sys.exit(__doc__)
    if not os.path.isdir(out): sys.exit("no directory %s: run `make quick` first" % os.path.relpath(out))
    if neg:
        dst = os.path.join(ROOT, "build", "negative_control", "out")
        shutil.rmtree(os.path.dirname(dst), ignore_errors=True); shutil.copytree(out, dst)
        victim = os.path.join(dst, "theorem", "blind_full_exact.log"); t = read(victim)
        if "= 8388608 subsets" not in t: sys.exit("negative control: the line to alter was not found; run `make quick` first")
        with open(victim, "w") as f: f.write(t.replace("= 8388608 subsets", "= 8388607 subsets"))
        n = run(dst, full, quiet=True)
        flagged = [c["what"] for c in CHECKS if c["prod"] == "theorem/blind_full_exact.log" and evaluate(c, dst)[0] == "MISMATCH"]
        print("negative control: in a copy of the outputs (build/negative_control/out) the count 8388608 of theorem/blind_full_exact.log")
        print("was changed to 8388607; rows that now report a mismatch: %d" % n["MISMATCH"])
        for w in flagged: print("   MISMATCH  " + w)
        print("negative control %s" % ("PASSED: the altered output is detected (check_outputs.py --out build/negative_control/out exits with status 1)"
                                       if n["MISMATCH"] else "FAILED: the altered output was NOT detected"))
        sys.exit(0 if n["MISMATCH"] else 1)
    n = run(out, full, table)
    print("\n%d rows: %d match, %d mismatch, %d missing%s" % (len(CHECKS), n["match"], n["MISMATCH"], n["missing"],
                                                             (", %d not run (long runs)" % n["notrun"]) if n["notrun"] else ""))
    sys.exit(0 if n["MISMATCH"] == 0 and n["missing"] == 0 else 1)


if __name__ == "__main__":
    main()
