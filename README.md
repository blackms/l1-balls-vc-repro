# Reproducibility package — the VC dimension of ℓ¹-balls in R^d is of order d log d

Programs, data, stored outputs and a checker for every computational statement of the paper: the lower bound
VC(B(1,d)) ≥ d + 1 + m(d − 2), m(k) = Σ_{i<k} s₂(i) (explicit point sets, verified exhaustively for d ≤ 10 and on
samples up to d = 47), the fixed-radius corollary, the digit-sum bounds and the table of bounds, the small-dimension
certificates, the superadditivity instances and the counts of circumscribed ℓ¹-spheres. Every decision is made in exact arithmetic (Python integers, `fractions`, int64
with an asserted overflow guard, 128-bit integers in C). Floating point (MILP solver, a pre-filter, search
heuristics) is used only to *find* balls or configurations, which are then decided exactly.

```
python3 verify_standalone.py data/points/printed_d4_n6.txt data/certificates/printed_d4_n6.cert.txt   # start here (§1)
make quick                    # about 6 minutes on one core; builds the one C library it needs
python3 check_outputs.py      # compares out/ with expected/ and with the numbers below; exit status 0 = all match
```

Reference run of the last two commands from a clean copy of the package (environment of §3):
**383.3 s wall-clock for `make quick`; `check_outputs.py`: 90 rows, 59 match, 0 mismatch, 0 missing**
(31 further rows belong to the long runs of `make full`, §6, and of `make standalone-d10`, §1). The table of that run, with every command line and
its time, is `expected/reference_run/check_outputs_quick.md`; the raw timings are
`expected/reference_run/times_quick.tsv`.

Notation: d = k + 2 is the dimension, n = k + 3 + m(k) = d + 1 + m(d − 2) the number of points
(d = 3, …, 10: n = 4, 6, 8, 11, 13, 16, 19, 23). The first k + 3 points of a set are the *chain*, the other m(k) the
*extra points*. A subset T of an n-point set is written as the integer mask Σ_{i ∈ T} 2^i (points counted from 0).

## 1. Checking a certificate by hand, and with the standalone verifier

**Definition.** A set P of n points of R^d is *shattered by closed ℓ¹-balls* if for every subset T ⊆ P there are a
centre c ∈ R^d and a radius r > 0 with {p ∈ P : ‖p − c‖₁ ≤ r} = T. A *certificate* is a list that gives, for each of
the 2^n subsets, one such pair (c, r) with rational entries. Checking it needs nothing but the definition: for every
listed ball compute the n distances ‖p − c‖₁ = Σ_j |p_j − c_j| in exact rationals and compare each with r. If no
distance equals r, the open ball cuts out the same subset, so the set is shattered by open balls as well.

**By hand.** The six points of R⁴ (`data/points/printed_d4_n6.txt`, k = 2):

```
p0 = (0, 0, 0, 0)   p1 = (77, 2, 2, 1)   p2 = (115, 8, 8, 37)   p3 = (117, 26, 26, 73)   p4 = (118, 27, 27, 77)   p5 = (-3, 6, 0, 0)
```

The line `37 359/10 89/10 31/10 153/2 249/2` of `data/certificates/printed_d4_n6.cert.txt` claims that the ball with
centre c = (35.9, 8.9, 3.1, 76.5) and radius r = 124.5 contains exactly the subset 37 = 2⁰ + 2² + 2⁵, i.e. {p0, p2, p5}.
The six distances are 124.4, 124.6, 124.4, 124.6, 124.6, 121.4 (for p0: 35.9 + 8.9 + 3.1 + 76.5; for p5:
38.9 + 2.9 + 3.1 + 76.5): p0, p2, p5 are inside, p1, p3, p4 outside, each by at least 1/10. The file has 64 such lines,
one per subset.

**By program.** `verify_standalone.py` (39 lines, standard library only, `fractions`; it imports nothing from the
package) reads a point file and a certificate file and does exactly this for every line:

```
$ python3 verify_standalone.py data/points/printed_d4_n6.txt data/certificates/printed_d4_n6.cert.txt
6 points in R^4; 64 balls checked; subsets certified: 64 of 64; min |distance - r| = 1/10 (no point on a sphere: the open balls cut out the same subsets)
SHATTERED: every subset is cut out by a closed l1-ball
```

Exit status 0 if and only if all 2^n subsets are certified; a wrong ball stops it with `FAIL: the ball given for
subset … contains exactly the subset …`. Formats: point file = one point per line, coordinates separated by blanks;
certificate file = one ball per line, `MASK c_1 … c_d r`, rationals written `7` or `-3/2`; text after `#` is ignored.

Every point set of `data/points/` that is claimed to be shattered has its certificate in `data/certificates/`
(same name, `.cert.txt`; list in §2.1), and `make standalone` runs the verifier on each pair. Three kinds of
certificates are too large to store and are instead written to a pipe and checked on the fly
(`tools/make_certificate.py … - | verify_standalone.py POINTS -`): the 16-point sets of R⁸ (65 536 balls) and the
19-point sets of R⁹ (524 288 balls) of both parametrisations in `make full` (target `standalone-full`), and the two
23-point sets of R^10 (8 388 608 balls each, of the order of 1 GB as text) by `make standalone-d10`, which is not
part of `make full` (printed parametrisation: 2374 s (39.6 min); alternative parametrisation: not run
when the package was assembled — its d = 9 pipe took 376 s (6.3 min), and d = 10 has 16 times as many
balls); for d = 10 the exhaustive programs of §4.1 and §4.2 are the practical route. `tools/make_certificate.py` and `tools/export_sets.py` only write balls; they share no code with the verifier.

The lists of circumscribed spheres (`data/spheres/spheres_d*.list.txt`) are not shattering certificates; they are
checked from the definition by `spheres/check_sphere_list.py` (standard library only), also in `make standalone`.

## 2. Layout

| path | content |
|---|---|
| `verify_standalone.py` | the standalone verifier of §1 |
| `theorem/` | the lower bound on the **printed parametrisation** (the point set as defined in the paper): constructor and exhaustive check `own_construction.py`; a second exhaustive program `second_exhaustive.py` on its own implementation `l1build.py`; three further verifiers: enumeration from the points alone (`blind_structure.py`, `blind_full_exact.py`, `blind_recheck_py.py`, loader `load_P.py`), the implementation from the text of the paper (`from_text.py`), the construction-agnostic check (`milp_lib.py`, `run_shatter.py`, `sample_milp.py`, `resolve_masks.py`) |
| `alt_parametrisation/` | the **alternative parametrisation** (the original construction, with other constants; appendix of the paper): constructor `perm_lift2.py`, its verifier `verify_local.py`, one-centre-per-subset variant `perm_lift.py` with `verify_cert.py`, samplers, `params_check.py`, structure-agnostic MILP check `mip_check.py` |
| `butterfly/` | the family of threshold tests on permutations: `butterfly.py`, `butterfly_sample.py`, `family_exhaustive.py`; heuristic searches for larger families `perm_indep.py`, `perm_indep2.py` |
| `digit_sums/` | the identity m(k) = Σ_{i<k} s₂(i) and the bounds on m: `digit_sum_check.py`, `mk_check.py`, `digitsum_exact.py`; the table of bounds: `bounds_table.py` |
| `spheres/` | circumscribed ℓ¹-spheres of d + 1 points: `spheres.c` (exact count, 128-bit integers), `sphlib.py`, `verify_spheres.py`, `comonotone.py`, `test_sph.py`, `search_sph.py`; second counting program `own_sphere_count.py`, `jitter_small.py`; chains: `chain_spheres.py`, `chain_spheres_all_boxes.py`, `perturbation_size.py`; `box_restriction.py` (third counter); `check_sphere_list.py` |
| `small_d/` | certificates for d = 3, 4, 5: verifiers `verify_cert.py`, `own_verify_smalld.py`, `recheck_cert.py`; `product_cert.py`; searches `vclib.py`, `vc_search.py`, `small_d3.py`; `test_vc.py`, `table_plus_origin.py`, `milp_smalld.py`, `small_d_checks.py` |
| `superadditivity/` | exact checks of instances of the superadditivity statements: `superadditivity_check.py` |
| `fixed_radius/` | the fixed-radius corollary (the point set without its first point is shattered by balls of one radius): `fixed_radius_exhaustive.py` (on `theorem/l1build.py`), `fixed_radius_second.py` (imports nothing), `fixed_radius.py` (on `theorem/from_text.py`) |
| `data/` | inputs, with `data/SHA256SUMS`: `points/` and `certificates/` (every point set the paper refers to, as text and JSON, each with its certificate; §2.1), `alt_parametrisation/` (tests `butterfly_k*.json`, certified sets `lift_k4..k8.json`, `vc_d6_n11_permlift.jsonl`, `vc_d7_n13_permlift.jsonl` and its input `perm_k4_m4.json`), `small_d/` (certificates as found), `source_tables/` (the numbers of the two five-point tables of arXiv:2611.13337), `spheres/` (configurations found by the searches; `spheres_d*.list.txt` = their spheres), `search_init/` (starting configurations of the heuristic searches) |
| `expected/` | stored outputs, by claim; `searches/` = stored outputs of the heuristic searches; `assembly_run/` and `reference_run/` (§7); `PATH_SCRUB.md` = list of the stored outputs that were cleaned |
| `tools/` | `run.sh` (logging and timing wrapper used by the Makefile), `same.sh` (byte comparison), `export_sets.py` (writes every file of `data/points`, `data/certificates` and the sphere lists), `make_certificate.py` |
| `Makefile`, `check_outputs.py`, `requirements.txt`, `MANIFEST.sha256` | run rules; comparison of produced and stored outputs; pinned versions; sha256 of every file |

`make` writes the library to `build/` and all outputs to `out/<claim>/` (for each log `X.log` also `X.log.err` =
standard error and `X.log.time` = seconds, exit status, command line); nothing else is written. All paths are relative
to the package directory: every program locates its inputs relative to its own file and can be started from any
working directory. Every program prints a usage message when called with wrong arguments.

Words used by the programs and their outputs: "own construction" = the printed parametrisation; "alt" = the
alternative parametrisation; "base points" = the chain; "extras" = the extra points; "tau" = the permutation of the
middle coordinates; "paper_lo", "paper_up", "paper table" = the lower bound 5⌊d/3⌋, the upper bound
max{4(d+1)log₂(4(d+1)), 110} and the five-point table of arXiv:2611.13337; "Lemma B/C" (output of `params_check.py`)
= the two lemmas of the appendix on the alternative parametrisation; "depth t" = balls B[c, ‖c‖₁ + t]. Some programs
label their lines with statement numbers of a draft: "Theorem 1" = the main theorem; "Lemma 1" = the lemma on the k!
spheres through the chain; "Lemma 2" = the lemma on the perturbed balls; "Lemma 3/4" = the lemmas on the family of
tests; "Cor. 3" = the bootstrap upper bound; "Prop4(b)" = the stability of the spheres under perturbation; "Lemma C" =
the lemma on chains (at most (d − 2)! spheres); "Prop. 6 (a)–(d)" = the parts of the proposition on superadditivity;
"chain of the theorem", "Theorem-1 chain", "jitter31" = the chain of the main theorem (and its jittered copies).

### 2.1 Point sets and certificates in `data/`

`NAME` stands for `data/points/NAME.txt` (text), `data/points/NAME.json` and, unless stated, the certificate
`data/certificates/NAME.cert.txt` accepted by `verify_standalone.py`. All of these files are rebuilt by
`tools/export_sets.py` and compared byte by byte in `make quick`.

| NAME | points | statement of the paper it supports |
|---|---|---|
| `printed_d3_n4`, `printed_d4_n6`, `printed_d5_n8`, `printed_d6_n11`, `printed_d7_n13`, `printed_d8_n16`, `printed_d9_n19`, `printed_d10_n23` | the point set of the main theorem for d = 3, …, 10 (chain first, then the extra points) | **the main theorem** (VC ≥ d + 1 + m(d − 2)); without its first point: **the fixed-radius corollary**; its first d + 1 points (the chain): the (d − 2)! spheres of **the proposition on circumscribed spheres**. Certificates stored for d ≤ 7; d = 8, 9, 10 through a pipe (§1) |
| `alt_d6_n11`, `alt_d7_n13`, `alt_d8_n16`, `alt_d9_n19`, `alt_d10_n23` | the sets of the second (alternative) parametrisation, 11, 13, 16, 19, 23 points | **the main theorem** for d = 6, …, 10, by the second parametrisation (the 23 points of R^10 of the appendix). Certificates stored for d = 6, 7; d = 8, 9, 10 through a pipe |
| `small_d3_n6_table_plus_origin` | the five points of the table of arXiv:2611.13337 (balls of radius ‖c‖₁) and the origin | **the proposition on small dimensions**, d = 3: six shattered points (balls B[c, ‖c‖₁ ± 1/2]) |
| `small_d3_n6_first`, `small_d3_n6_second` | two further 6-point sets of R³, found by two searches | the same statement |
| `small_d4_n8` | 8 points of R⁴ | **the proposition on small dimensions**: VC ≥ 8 for d = 4 |
| `small_d5_n9` | 9 points of R⁵ (the 8 points and one point on a new axis) | **the proposition on small dimensions**: VC ≥ 9 for d = 5 |
| `small_d4_n7_depth7` | 7 points of R⁴; certificate with radii ‖c‖₁ + 7 | **the proposition on superadditivity**, certified value at fixed depth 7 (hence VC ≥ 7j for d = 4j) |
| `small_d3_n5_depth0` | 5 points of R³; certificate with radii ‖c‖₁, strict margin 3/16 | **the proposition on superadditivity**, a strict depth-0 block |
| `superadd_d7_n12`, `superadd_d6_n9` | 12 points of R⁷, 9 points of R⁶ | **the proposition on superadditivity**, part VC(d₁ + d₂ + 1) ≥ VC(d₁) + VC(d₂) |
| `superadd_d8_n14_depth7`, `superadd_d6_n10_depth0` | 14 points of R⁸ (radii ‖c‖₁ + 7), 10 points of R⁶ (radii ‖c‖₁) | **the proposition on superadditivity**, part "fixed depth is superadditive" |
| `superadd_d6_n11` | 11 points of R⁶ | **the proposition on superadditivity**, part "free radius + strict depth 0" |
| `superadd_d7_n12_table`, `superadd_d6_n11_table` | 12 points of R⁷ and 11 points of R⁶ built from the table of arXiv:2611.13337 and the origin only | the same two parts, on published data only (instances of `small_d/small_d_checks.py`) |
| `spheres_d2_n3`, `spheres_d3_n4`, `spheres_d4_n5`, `spheres_d5_n6`, `spheres_d6_n7`, `spheres_d7_n8` | d + 1 integer points of R^d; no shattering certificate: the spheres are listed in `data/spheres/spheres_d{d}.list.txt` (1, 4, 12, 30, 96, 306 lines, checked by `spheres/check_sphere_list.py`) | **the proposition on circumscribed spheres**, the table of configurations for d = 2, …, 7 |

The certificate of a fixed-depth set is an ordinary certificate (centre and radius per subset) in which every radius
equals ‖c‖₁ + t; that property is checked by the programs of §4.4 and §4.5, not by `verify_standalone.py`.

## 3. Environment of the reference run

| | |
|---|---|
| operating system | Ubuntu 26.10, x86_64 (Linux 7.3.0) |
| Python | 3.12.16 |
| numpy | 2.5.5 |
| scipy | 1.18.1 (`scipy.optimize.milp`, i.e. the HiGHS solver bundled with scipy: `theorem/milp_lib.py`, `small_d/vclib.py`) |
| highspy | 1.16.0 (`alt_parametrisation/mip_check.py` only) |
| C compiler | gcc 15.3.0 (Ubuntu 15.3.0-4ubuntu1); GNU Make 4.4.1 |

`requirements.txt` pins the three Python packages (`python3 -m venv .venv && .venv/bin/pip install -r requirements.txt`,
then `make PY=.venv/bin/python quick`). `verify_standalone.py`, `theorem/from_text.py`, `theorem/l1build.py`,
`theorem/second_exhaustive.py`, `theorem/blind_recheck_py.py`, `theorem/resolve_masks.py`, `fixed_radius/`, `digit_sums/`,
`superadditivity/`, the verifiers of `small_d/` and `small_d/small_d_checks.py`, `butterfly/butterfly*.py`,
`butterfly/family_exhaustive.py`, `spheres/chain_spheres*.py`, `spheres/box_restriction.py`, `spheres/perturbation_size.py` and
`spheres/check_sphere_list.py` need the standard library only.

The only compiled file is `spheres/spheres.c`, built by the Makefile with the recorded line

```
gcc -O2 -fPIC -shared -o build/libspheres.so spheres/spheres.c -lm
```

(`make build`; the line is also written to `build/BUILD_LINE.txt`). The exact counts use `__int128` and do not depend
on the flags. No binary is shipped.

All programs are single-threaded. The Makefile exports `OMP_NUM_THREADS=1` (also `OPENBLAS_NUM_THREADS`,
`MKL_NUM_THREADS`) and `PYTHONDONTWRITEBYTECODE=1`. The HiGHS solver called through scipy may start helper threads of
its own; for a strict one-core run use `taskset -c 0 make quick`. The exact results do not depend on threads.

## 4. One command per computational statement (`make quick`)

Each row gives the command (as run by the Makefile from the package directory), what its output must show, and the
time of the reference run on one core. "exhaustive" = every subset (or every object of the stated finite family) is
decided exactly; "sampled" = a seeded random sample is decided exactly (§5). Stored output = the file under
`expected/` with which `check_outputs.py` compares.

### 4.0 Stored point sets and certificates — `make data-check standalone`

| statement | command | expected output | kind | time |
|---|---|---|---|---|
| each of the 21 stored point sets with a certificate (§2.1) is shattered | `python3 verify_standalone.py data/points/NAME.txt data/certificates/NAME.cert.txt` for every NAME | `subsets certified: 2^n of 2^n` and `SHATTERED: every subset is cut out by a closed l1-ball`, 21 times | exhaustive | 6.0 s |
| the listed spheres of the six configurations are transversal circumscribed spheres | `python3 spheres/check_sphere_list.py data/points/spheres_dD_n(D+1).txt data/spheres/spheres_dD.list.txt`, D = 2, …, 7 | `1`, `4`, `12`, `30`, `96`, `306 pairwise distinct transversal circumscribed l1-spheres verified` | exact | 0.2 s |
| every file of `data/points`, `data/certificates` and every sphere list is what the programs produce; the four programs that construct the printed parametrisation agree point by point (d = 3, …, 10) | `python3 tools/export_sets.py out/data` (`make data-check`) | `printed parametrisation, k = 1..8: the four programs build identical point sets`; 93 files identical | exact | 9.8 s |

### 4.1 The lower bound, printed parametrisation — `make theorem`

| statement | command | expected output | kind | time |
|---|---|---|---|---|
| d = 3, …, 10: the n = 4, 6, 8, 11, 13, 16, 19, 23 points are shattered; each of the 2^n subsets is produced exactly once by the ball of the construction, with margin 1/(2k + 6) | `python3 theorem/own_construction.py exhaustive 1 2 3 4 5 6 7 8` | eight lines `own construction k=… : all 2^n=… subsets realised, exact; min margin 1/8, 1/10, 1/12, 1/14, 1/16, 1/18, 1/20, 1/22` (2^23 = 8 388 608 for d = 10) | exhaustive | 14.4 s |
| the same statement by the implementation from the text of the paper, d = 3, …, 9 | `python3 theorem/from_text.py all K` for K = 1, …, 7 | `from-text k=K …: 2^n subsets (2^n distinct; ALL 2^n) realised by closed l1-balls, exact Fractions; min \|dist-r\| = 1/(2K+6)` | exhaustive | 142 s (2.4 min) (of which K = 7: 129 s (2.1 min)) |
| the same statement without knowledge of the construction, d = 4, 5: for every subset a MILP searches a ball, which is verified in exact rationals | `python3 theorem/run_shatter.py 2`, `… 3` | `RESULT k=2 …: exact-verified 64/64; not found 0`, `RESULT k=3 …: exact-verified 256/256; not found 0`, each with `>= eps: True` | exhaustive (MILP search + exact check) | 1.0 s, 5.4 s |
| the same statement by the second exhaustive program (own implementation `l1build.py`), d = 3, …, 9; also the worked example k = 2 and, for k ≤ 6, all k! spheres | `python3 theorem/second_exhaustive.py 7` | `k=K d=… n=… m(k)=…: all 2^n=… subsets realised, each by one ball; min margin chain 1/(2K+6) (=1/(2k+6)), extras …`, then `OK` | exhaustive | 11.1 s |

### 4.2 The lower bound, alternative parametrisation, d = 4, …, 10 — `make alt`

| statement | command | expected output | kind | time |
|---|---|---|---|---|
| the tests of the family are onto {0,1}^m over all k! permutations, k = 2, …, 8 (m = 1, 2, 4, 5, 7, 9, 12) | `python3 butterfly/butterfly.py K out/butterfly/butterfly_kK.json` (`make butterfly`) | `brute force over k! permutations: 2^m distinct patterns (target 2^m) -> onto: True`; the seven files identical to `data/alt_parametrisation/butterfly_k*.json` | exhaustive | 0.7 s |
| all bit vectors, k = 2, …, 11: distinct permutations, test vector = bits, min \|deficit − θ\| = 6 | `python3 butterfly/family_exhaustive.py 11` | ten lines `k=… m=…: all 2^m bit vectors -> distinct permutations, test vector == bits; min \|deficit - theta\| = 6` | exhaustive | 5.0 s |
| d = 6, …, 10: 11, 13, 16, 19, 23 points, every subset realised (int64 scaled integers, overflow-guarded); radii 106 220, 436 047, 1 718 866, 6 551 861, 24 316 344 | `python3 alt_parametrisation/perm_lift2.py data/alt_parametrisation/butterfly_kK.json out/alt_parametrisation/lift_kK.json`, K = 4, …, 8 | `k=K m=… : n=… points in R^d ; … spheres used (radius …) ; all 2^n subsets realised`; files identical to `data/alt_parametrisation/lift_k*.json` | exhaustive | 5.7 s |
| the same five sets, verifier that knows nothing about chains or permutations (recomputes sign matrices, all perturbed balls, all distances; plus pure-`fractions` re-checks of random balls) | `python3 alt_parametrisation/verify_local.py data/alt_parametrisation/lift_kK.json 2000` | `realised subsets 2^n / 2^n -> shattered: True ; Fraction re-checks: 2016, 2016, 2048, 2048, 4096` | exhaustive (+ sampled re-check, seed 1) | 24.1 s |
| the same five sets **from the points alone** (the loader keeps only the field `P`): for every subset an explicit ball in (¼Z)^{d+1}, re-checked from the definition in exact integers; bitmap of size 2^n full | `python3 theorem/blind_full_exact.py 4 5 6 7 8` | `k=K d=… n=…: ALL 2^n = … subsets realised by explicit balls, exact check OK; min \|dist-r\| = 1/2; #tau used 16, 32, 128, 512, 4096` | exhaustive | 20.3 s |
| the same balls in pure Python integers (no numpy), d = 6, 7, 8 | `python3 theorem/blind_recheck_py.py 4:all 5:all 6:all` | `pure-python recheck k=K: 2^n balls (2^n distinct subsets = ALL) OK` | exhaustive | 11.7 s |
| structure read from the points: among all (k+2)! bijections coordinates ↔ steps exactly k! are valid (24, 120, 720 for k = 4, 5, 6); all k! permutations give a sphere of the same radius (k = 4, …, 8); the map permutation ↦ pattern of the extra points is onto (16, 32, 128, 512, 4096); min margin of the extra points 24 | `python3 theorem/blind_structure.py` | identical to `expected/theorem/blind_structure.log` | exhaustive | 12.3 s |
| d = 4, 5 (6 and 8 points, radii 6 022 and 24 937): constructor and verifier | `make alt-k23` | `all 64 subsets realised`, `all 256 subsets realised`; `shattered: True` | exhaustive | 0.5 s |
| d = 6, 7, third path: one explicit centre for every subset, checked by a `fractions`-only verifier | `python3 alt_parametrisation/perm_lift.py …`, `python3 alt_parametrisation/verify_cert.py data/alt_parametrisation/vc_d6_n11_permlift.jsonl data/alt_parametrisation/vc_d7_n13_permlift.jsonl` | `True all 2048 subsets realised; … min \|dist - r\| = 1/4`, `True all 8192 subsets realised; … 1/4`; rebuilt files identical | exhaustive | 5.7 s |
| parameter conditions of the alternative parametrisation for k = 2, …, 150; magnitudes in the int64 arithmetic at k = 8 | `python3 alt_parametrisation/params_check.py 150` | `… hold for every k in 2..150 (max q0/c_b = 0.0245)`; `… -> True` | exact | 0.7 s |

The two input files `lift_k2.json`, `lift_k3.json` (d = 4, 5) that `spheres/jitter_small.py` reads are not stored
as data: they are generated by `make alt-k23`, i.e. for K = 2, 3

```
python3 butterfly/butterfly.py K out/alt_parametrisation/butterfly_kK.json
python3 alt_parametrisation/perm_lift2.py out/alt_parametrisation/butterfly_kK.json out/alt_parametrisation/lift_kK.json
```

and compared byte by byte with the copies kept in `expected/alt_parametrisation/`.

The stored third-path certificate for d = 6 was built from `data/alt_parametrisation/perm_k4_m4.json` (four tests
found by the search `butterfly/perm_indep2.py`), the one for d = 7 from `butterfly_k5.json`; the Makefile uses the
same inputs.

### 4.3 Digit sums — `make digit-sums`

| statement | command | expected output | kind | time |
|---|---|---|---|---|
| recursion m(k) = ⌊k/2⌋ + m(⌊k/2⌋) + m(⌈k/2⌉) equals Σ_{i<k} s₂(i); (k/2)log₂k − k/2 + 1/2 ≤ m(k) ≤ (k/2)log₂k; for all k ≤ 10⁶ | `python3 digit_sums/digit_sum_check.py 1000000 3000` | seven lines; min slack of the upper bound over non-powers of 2: 0.377444 at k = 3; of the lower bound: 0.500000 at k = 2; max ((k/2)log₂k − m(k))/k = 0.207518 at k = 699051 | exhaustive on the range (integers; exact big integers for k ≤ 3000; 40-digit decimals with slack > 10⁻²⁵ otherwise) | 23.5 s |
| the bounds in exact integer form, 4^{m(k)} ≤ k^k ≤ 2^{2m(k)+k−1}, for k ≤ 6000; equality in the upper bound exactly at the powers of 2, in the lower bound exactly at k = 1; the extremal recurrence G(n) = max_i [i + G(i) + G(n − i)] equals m(n) for n ≤ 2000 | `python3 digit_sums/digitsum_exact.py 6000` | identical to `expected/digit_sums/digitsum_exact.log`, last line `OK` | exhaustive on the range (exact integers) | 1.2 s |
| the table of bounds: main theorem, best certified lower bound, 5⌊d/3⌋, embedding bound ⌊(3·2^{d−1}+1)/2⌋, bootstrap bound (d+1)(log₂(d+1) + 2log₂log₂(4d+4) + 6.45) and its floor, bound of arXiv:2611.13337, for d = 1, …, 12, 18, 34, 66, 130, 258, 1026; log₂(32e) = 6.4426950; the ratios to d·log₂d | `python3 digit_sums/bounds_table.py` | identical to `expected/digit_sums/bounds_table.log` (e.g. d = 10: 23, 162.9, 240.2; d = 1026: 6147, 24263.0, 49313.3), last line `OK` | exact evaluation of closed formulas (50-digit decimals) | 5.3 s |
| identity for k ≤ 65 536; m(k) < (k/2)⌊log₂k⌋ for 21 781 values (first 9, 17, 18, 19, 33); table of d + 1 + m(d − 2) against the bounds of arXiv:2611.13337 (d = 10: 23, 15, 240.2; d = 34: 115; d = 1026: 6147) | `python3 digit_sums/mk_check.py` | identical to `expected/digit_sums/mk_check.log` | exhaustive on the range; the ratio columns use float logarithms | 0.1 s |

### 4.4 Small dimensions — `make small-d`

| statement | command | expected output | kind | time |
|---|---|---|---|---|
| 6 points of R³ (64/64, min margin 11/64), 8 points of R⁴ (256/256, 1/64), 9 points of R⁵ (512/512, 1/64), 7 points of R⁴ at fixed depth t = 7 (128/128, 1/32), 5 points of R³ at depth 0 (32/32, 3/16) | `python3 small_d/verify_cert.py data/small_d/vc_*.jsonl` (six files) | `… : True all N subsets realised; … min \|dist - r\| = …` | exhaustive | 0.1 s |
| the first four of these, second verifier (no shared code) | `python3 small_d/own_verify_smalld.py …` | `N/N subsets exact OK`, same margins | exhaustive | 0.1 s |
| second 6-point set of R³ (−12,1,−12), (−4,−7,−2), (−12,−5,−4), (−9,10,−9), (3,4,7), (5,6,4) | `python3 small_d/recheck_cert.py data/small_d/own_d3_n6_seed1.json` | `64/64 subsets exact OK, min margin 0.13` | exhaustive | 0.0 s |
| the 9-point certificate of R⁵ is the product of the 8-point one with one point on a new axis | `python3 small_d/product_cert.py data/small_d/vc_d4_n8_gen_s0.jsonl out/small_d/vc_d5_n9_product.jsonl` | `verified exactly for all 512 subsets; extra point 16008 * e_5`; file identical to the stored one | exhaustive | 0.1 s |
| the five-point table of arXiv:2611.13337 (balls with the origin on the sphere): 32/32; with margin ≥ 1; with the origin added, six points, 64/64 for closed and open balls | `python3 small_d/test_vc.py`; `python3 small_d/table_plus_origin.py` | `patterns 32 failing exact check: []`; `32 /32; min \|dist-r\| = 1`; `64 /64` | exhaustive | 0.7 s, 1.7 s |
| the four small-d sets without their certificates: MILP search + exact check of every subset | `python3 small_d/milp_smalld.py` | `64/64`, `64/64`, `256/256`, `512/512 subsets exact-verified; bad []` | exhaustive (MILP search + exact check) | 23.5 s |

The row that follows runs one more program on the same statements.

| statement | command | expected output | kind | time |
|---|---|---|---|---|
| the two five-point tables of arXiv:2611.13337 (32/32 each: radius ‖c‖₁ with margin 1; radius 20.5); table + origin: six points, 64/64; ‖Tx‖_∞ = ‖x‖₁ for the embedding of ℓ¹₃ into ℓ^∞₄ on 20 000 random vectors; the certificates for d = 4, 5 and depth 7; instances of the superadditivity statements on published data: 11 points of R⁶, lifting to R⁴, 12 points of R⁷, 14 points of R⁸ | `python3 small_d/small_d_checks.py` | identical to `expected/small_d/small_d_checks.log`, last line `OK` | exhaustive (the embedding identity: sampled, seed 3) | 2.5 s |

### 4.5 Superadditivity — `make superadditivity`

| statement | command | expected output | kind | time |
|---|---|---|---|---|
| instances built from certified sets: 12 points of R⁷ (4096 subsets), 9 points of R⁶ (512), 14 points of R⁸ at depth 7 (16 384), 10 points of R⁶ at depth 0 (1024), lifting of 6 points to depth-0 balls of R⁴ (64, strict), 11 points of R⁶ (2048) | `python3 superadditivity/superadditivity_check.py` | lines `T1 (a)`, `T1 (b)`, `T2 (a)`, `T2 (b)`, `T3`, `T4`, each `all … subsets realised …, exact` | exhaustive | 3.6 s |

### 4.6 Circumscribed spheres — `make spheres`

| statement | command | expected output | kind | time |
|---|---|---|---|---|
| d + 1 integer points of R^d with exactly 1, 4, 12, 30, 96, 306 transversal circumscribed ℓ¹-spheres, d = 2, …, 7 (all (d+2)^d boxes, fraction-free elimination in 128-bit integers; every counted sphere re-solved with `fractions`) | `python3 spheres/verify_spheres.py` | `d=…  exact count=N  fractions-verified=N` with N = 1, 4, 12, 30, 96, 306 | exhaustive | 3.7 s |
| the same six configurations, second counting program (boxes K ∈ {1..d}^d, float pre-filter, every candidate decided with `fractions`) | `python3 spheres/own_sphere_count.py table 7` | `own exact count` 1, 4, 12, 30, 96, 306 | exhaustive over {1..d}^d | 1.2 s |
| chains for d = 4, 5 after random jitter (every coordinate moved by a multiple of 1/1000 in [−1/25, 1/25]): exactly 2 and 6 = (d − 2)! spheres, five jitters each, for the chain of either parametrisation | `python3 spheres/jitter_small.py --lift-dir out/alt_parametrisation` | four lines `unperturbed 2; … [2, 2, 2, 2, 2]`, `unperturbed 6; … [6, 6, 6, 6, 6]` | exact count; jitter sampled (seeded) | 0.1 s |
| co-monotone chains with jittered increments, d = 2, …, 8: permutation model = exact box count = 1, 1, 2, 6, 24, 120 (d ≤ 7); 720 spheres verified with `fractions` at d = 8 | `python3 spheres/comonotone.py 8 7` | `d=…  (d-2)!=N  permutation model=N  exact box count=N  fractions-verified spheres=N` | exact count; jitter sampled (seeded) | 3.5 s |
| box restriction: on the configurations for d = 2, …, 5 the count over all (d+2)^d boxes is 1, 4, 12, 30, and no non-singular box has a K_i in {0, d + 1} (third counter, `fractions` only) | `python3 spheres/box_restriction.py data/spheres/sph_d2_s0.jsonl … sph_d5_s1.jsonl` | `… all … boxes: N transversal circumscribed spheres …; non-singular boxes …, of which with some K_i in {0, d+1}: 0` | exhaustive | 0.2 s |
| chains, second program (imports nothing): all boxes for the chain of the theorem and 4 × (300, 60, 6) random rational chains in d = 3, 4, 5 (max 1, 2, 6 = (d − 2)!, no mismatch with the bijection count); hill-climb; perturbations of sup-size < 1/(2d + 2): counts 1, 2, 6 | `python3 spheres/chain_spheres_all_boxes.py out/spheres/chain_spheres_all_boxes.lines.txt` | identical to `expected/spheres/chain_spheres_all_boxes.log` | exact counts; chains sampled (seeded) | 12.9 s |
| perturbations of the chain of the theorem of sup-size < 1/(2d): 400 / 60 / 3 perturbations for d = 3, 4, 5, counts 1, 2, 6 throughout | `python3 spheres/perturbation_size.py out/spheres/perturbation_size.lines.txt` | `counts {1: 400}`, `{2: 60}`, `{6: 3}` | exact counts; perturbations sampled (seeded) | 1.0 s |
| the three counters (exact in C, fast in C, `fractions` in Python) agree on 525 random configurations, d = 2, 3, 4 | `python3 spheres/test_sph.py` | `mismatches so far 0` (three lines) | sampled (seeded) | 7.8 s |

`own_sphere_count.py` enumerates only the boxes with 1 ≤ K_j ≤ d, i.e. it presupposes that a box with some
K_j ∈ {0, d + 1} hosts no transversal sphere; `spheres.c` enumerates all (d + 2)^d boxes, and `spheres/box_restriction.py`
(a third counter, over all boxes) reports for each configuration that no non-singular box has such a K_j. The three
counts agree on the six configurations. The configurations for d = 6, 7 were found by a search started from a chain: the counts are
lower bounds for the maximum, not maxima.

### 4.7 The fixed-radius corollary — `make fixed-radius`

| statement | command | expected output | kind | time |
|---|---|---|---|---|
| d = 3, …, 9: the d + m(d − 2) = 3, 5, 7, 10, 12, 15, 18 points other than the first chain point are shattered by balls of the single radius r = 37/2, 249/2, 1385/2, 6733/2, 29901/2, 124673/2, 496465/2; d = 10, 18, 34 (22, 50, 114 points): 3000 random subsets each | `python3 fixed_radius/fixed_radius_exhaustive.py 7 8,16,32 3000` | `k=K d=…: n = k+2+m(k) = N points (P without p_0); ALL 2^N = … subsets realised by balls of the single radius r = …; min margin: chain 1/(2K+6), …`; three lines `3000 random subsets (seed 20261129) + 6 special ones, all realised …`; `OK` | exhaustive (d ≤ 9); sampled (d = 10, 18, 34) | 8.5 s |
| the same for d = 3, …, 7 by a second program that imports nothing; the first point is forced (its side is the complement of that of the last chain point); the k = 2 instance | `python3 fixed_radius/fixed_radius_second.py 5 out/fixed_radius/fixed_radius_second.lines.txt` | `k=K d=… \|P\p0\|=N … subsets=2^N/2^N single radius r=… min margin chain=1/(2K+6) … p0 forced …: True` | exhaustive | 0.8 s |
| the same for d = 3, …, 7 by a third program (on the implementation from the text) | `python3 fixed_radius/fixed_radius.py 5` | five lines `k=… d=…: N = d + m(d-2) points, all 2^N subsets by balls of the single radius …; min margin 1/(2k+6)` | exhaustive | 0.7 s |

## 5. Seeds

Every program that draws random numbers takes `--seed`; where a default exists it is the value hard-coded in the
first run and is printed by `--help`. The Makefile passes the seeds of the reference run (variables `SEED_…` at its
top). **The exhaustive results of §4 do not depend on any seed.** What does:

| program | seed (reference run) | numbers that depend on the seed |
|---|---|---|
| `theorem/own_construction.py sampled K N --seed S` | S = K for K = 13, 16, 21, 27, 32, 45; S = 3 for K = 9; S = 4 for K = 11 | which bit vectors are drawn, hence the count "distinct tau" (1782 for K = 9, 1979 for K = 11; equal to N in the other six runs). The seeds of the first runs were not recorded; S = 3 and S = 4 are the smallest seeds ≥ 0 that reproduce the two stored counts (S = 9 gives 1781 for K = 9). The other numbers of the line (4N balls exact OK, min margin 1/(2K+6), max \|coordinate\|) are the same in the stored runs and in the reference run |
| `theorem/own_construction.py exhaustive … [--seed S]` | default S = K | nothing printed (the seed selects the 300 balls of a pure-Python spot check) |
| `theorem/blind_recheck_py.py [--seed S] K:N` | default S = 1000 (seed S + K) | the count of distinct subsets among the N random balls (56 789 for 7:60000, 59 780 for 8:60000) |
| `theorem/from_text.py sample K N [--seed S]` | default S = 20261129 (seed S + K) | the count of distinct subsets (99 366 of 100 000 for K = 8) |
| `theorem/sample_milp.py MODE K N --seed S` | printed, K = 6: S = 6 (seed of the first run not recorded); alt, K = 8: S = 8 | which subsets are drawn; for alt, K = 8, S = 8 is the smallest seed whose 200 draws contain the four subsets named in the stored output (§6) |
| `alt_parametrisation/mip_check.py K N --seed S` | S = 11, 12, 13 for K = 6, 7, 8; S = 1 for the 200-draw run at K = 4 | which subsets, and how many distinct ones (1485 of 1500 draws for K = 6; 188 of 200 for K = 4) |
| `alt_parametrisation/verify_local.py FILE M [--seed S]` | default S = 1 | which balls get the pure-`fractions` re-check (their number is fixed by M) |
| `butterfly/butterfly_sample.py K N [--seed S]`, `alt_parametrisation/perm_lift_sample.py K N [--seed S]` | defaults 7 and 11 | which bit vectors / subsets are drawn |
| `spheres/jitter_small.py [--seed S]`, `spheres/own_sphere_count.py jitter K… [--seed S]`, `spheres/comonotone.py … [--seed S]`, `spheres/test_sph.py [--seed S]` | defaults 0, 0, 0, 1 (`jitter_small.py` uses S + 100k + 11 and S + 100k + 9 for its two chains, `own_sphere_count.py` uses S + K) | the jitters and random configurations; in `comonotone.py` also the printed point set |
| `fixed_radius/fixed_radius_exhaustive.py … [--seed S]` | default S = 20261129 | which subsets are drawn for d = 10, 18, 34 (the seed is printed in the line) |
| `spheres/chain_spheres.py [--seed S]`, `spheres/chain_spheres_all_boxes.py OUT [--seed S]`, `spheres/perturbation_size.py OUT [--seed S]` | defaults 20261129, 4242, 77 | the random chains and perturbations, hence the histograms of counts printed; the maxima and the counts (d − 2)! for the perturbed chains of the theorem are the statements checked |
| `small_d/small_d_checks.py [--seed S]` | default S = 3 | nothing printed (the 20 000 random vectors of the embedding identity) |
| `small_d/small_d3.py --seed S` | S = 1 | the 6-point set found (seed 1: the stored set, at iteration 1191) |
| `small_d/table_plus_origin.py [--seed S]` | default S = 0 | the second part of its output only (a random search for a further 6-point set). The stored output of the first run (`expected/small_d/table_plus_origin.log`) was produced with a seed that was not recorded: none of the seeds 1, …, 60 reproduces its second part, and the default seed 0 gives the output kept in `expected/assembly_run/small_d/table_plus_origin.log`. `check_outputs.py` compares the first part only (32/32 and 64/64), which uses no random numbers |
| `small_d/vc_search.py`, `spheres/search_sph.py`, `butterfly/perm_indep.py`, `butterfly/perm_indep2.py` (`--seed` required) | — | everything: these are heuristic searches with a wall-clock budget and are not reproducible run to run; they are not part of `make quick` / `make full`; their stored outputs are in `expected/searches/` and `data/spheres/` |

## 6. `make full`: sampled runs for larger d, MILP runs, long exhaustive runs

`make full` runs `make quick` and then the following (one core; `NPROC=2 make full` lets `mip_check.py` use two
worker processes). Times are those measured when the package was assembled: every command below was run once, on one
core, with the command line of the Makefile, target by target (not as a single invocation of `make full`).

| statement | command | expected output | kind | time |
|---|---|---|---|---|
| printed parametrisation, second exhaustive program, d = 3, …, 10 (2^23 subsets for d = 10) | `python3 theorem/second_exhaustive.py 8` | identical to `expected/theorem/second_exhaustive_k8.log`: last line before `OK`: `k=8 d=10 n=23 m(k)=12: all 2^23=8388608 subsets realised, each by one ball; min margin chain 1/22 (=1/(2k+6)), extras 63/22; max \|coordinate\| 911986` | exhaustive | 254 s (4.2 min) |
| the certificates of the 16-point sets of R⁸ and of the 19-point sets of R⁹ (both parametrisations), written to a pipe and checked by the standalone verifier | `python3 tools/make_certificate.py printed 6 - \| python3 verify_standalone.py data/points/printed_d8_n16.txt -`; likewise `alt 6`, `printed 7`, `alt 7` | `subsets certified: 65536 of 65536` (twice), `524288 of 524288` (twice), each `SHATTERED` | exhaustive | 10.9 s, 24.1 s, 120 s (2.0 min), 376 s (6.3 min) |
| printed parametrisation, samples: d = 11, 13, 15, 18, 23, 29, 34, 47 (n = 25, 31, 38, 51, 66, 90, 115, 163; max \|coordinate\| up to 1.2·10²⁵) | `python3 theorem/own_construction.py sampled K N --seed S` with (K, N) = (16, 3000), (32, 1500), (9, 2000), (11, 2000), (13, 2000), (21, 1500), (27, 1000), (45, 300) | `sampled N bit-vectors x …, 4 chain patterns each: 4N balls exact OK; min margin 1/(2K+6)` | sampled | 86.8 s |
| implementation from the text, samples: d = 10 (100 000 random subsets), 18 (3000), 34 (500), 13 (5000) | `python3 theorem/from_text.py sample K N` | `N subsets (… distinct; random) realised by closed l1-balls, exact Fractions; min \|dist-r\| = 1/(2K+6)` | sampled | 36.1 s |
| pure-Python-integer re-check of the balls of `blind_full_exact.py`, d = 9, 10: 60 000 random balls each | `python3 theorem/blind_recheck_py.py 7:60000 8:60000` | `60000 balls (56789 distinct subsets, random) OK`, `60000 balls (59780 distinct subsets, random) OK` | sampled | 38.2 s |
| alternative parametrisation, samples: tests for k = 13, 16, 32, 64 (2000 bit vectors each, 0 mismatches); d = 18 (51 points, 3000 random subsets), d = 34 (115 points, 300) | `python3 butterfly/butterfly_sample.py K 2000`; `python3 alt_parametrisation/perm_lift_sample.py 16 3000`, `… 32 300` | `mismatching test values: 0`; `… random subsets, all realised exactly by the prescribed balls` | sampled | 3.0 s; 4.8 s, 2.1 s |
| construction-agnostic check, printed parametrisation: d = 6 and d = 7, every subset (2048 and 8192); d = 8, 1000 random subsets | `python3 theorem/run_shatter.py 4`, `… 5`; `python3 theorem/sample_milp.py printed 6 1000 --seed 6` | `exact-verified 2048/2048; not found 0`, `exact-verified 8192/8192; not found 0`; `1000/1000 random subsets exact-verified; bad []` | MILP search + exact check: exhaustive (d = 6, 7), sampled (d = 8) | 75.0 s; 566 s (9.4 min); 140 s (2.3 min) |
| construction-agnostic check on the 23 points of R^10 of the alternative parametrisation: 200 random subsets; see the warning below | `python3 theorem/sample_milp.py alt 8 200 --seed 8`; `python3 theorem/resolve_masks.py 8 4099234 5234371 7659343 1347843` | `196/200 random subsets exact-verified; bad [(4099234, 'exact_fail'), (5234371, 'infeasible'), (7659343, 'infeasible'), (1347843, 'exact_fail')]`; then four lines `explicit ball found, realised mask == target: True, exact min margin 1/4` | MILP search + exact check, sampled; exact | 115.9 s; 15.3 s |
| structure-agnostic MILP on the stored sets of the alternative parametrisation (points only): d = 6 and d = 7, every subset (2048, 8192); random subsets for d = 8 (1485 distinct among 1500 draws), d = 9 (600), d = 10 (400) | `python3 alt_parametrisation/mip_check.py K WHAT --seed S` (`make alt-full`) | `subsets tried N …; exact-verified balls N; unresolved 0; min exact margin 1.0` | MILP search + exact check: exhaustive (d = 6, 7), sampled (d = 8, 9, 10) | d = 6: 499 s (8.3 min) on one core; d = 7: 2987 s (49.8 min) on one core; d = 8: 881 s (14.7 min) on one core; d = 9: 962 s (16.0 min) on one core; d = 10: 2096 s (34.9 min) on one core |
| second search for 6 shattered points of R³ | `python3 small_d/small_d3.py --seed 1 --outdir out/small_d` | `seed 1 iter 1191 SHATTERED 6 points in R^3 (exact): …`; certificate identical to `data/small_d/own_d3_n6_seed1.json` | search (seeded) + exact certificate | 79.1 s |
| box restriction on the configurations for d = 6, 7: 96 and 306 spheres over all 262 144 and 4 782 969 boxes, no non-singular box with a K_i in {0, d + 1} | `python3 spheres/box_restriction.py data/spheres/sph_d6_chain.jsonl data/spheres/sph_d7_chain.jsonl` | identical to `expected/spheres/box_restriction_d67.log` | exhaustive | 31.7 s |
| chains: for the chain of the main theorem and for 3 × (40, 24, 8) random chains in d = 3, 4, 5 the count over all (d+2)^d boxes equals the count of the valid bijections coordinates ↔ steps, is at most (d − 2)!, and equals (d − 2)! for the chain of the theorem and its jittered copies; the bijection count on 20 000 / 20 000 / 8000 / 1500 / 250 random chains of two kinds for d = 3, …, 7 never exceeds (d − 2)! | `python3 spheres/chain_spheres.py` | identical to `expected/spheres/chain_spheres.log`, last line `seed 20261129 OK` | exact counts; chains sampled (seeded) | 209 s (3.5 min) |
| chains of the alternative parametrisation for d = 6, 7, 8 after random jitter: exactly 24, 120, 720 spheres, three jitters each | `python3 spheres/own_sphere_count.py jitter 4 5 6` | nine lines `transversal circumscribed spheres = 24` / `120` / `720` | exact count; jitter sampled (seeded) | 250 s (4.2 min) |

The stored d = 10 run of `mip_check.py` was stopped by a wall-clock budget after 366 of its 400 subsets (three worker
processes; option `--budget`); the Makefile runs all 400, and `check_outputs.py` requires for this row that every
subset tried is exact-verified. After `make full`, run `python3 check_outputs.py --full`.

**A MILP answer "infeasible" is never used as a proof.** The MILP programs (`theorem/milp_lib.py` and its drivers,
`alt_parametrisation/mip_check.py`, `small_d/vclib.py`) are used in one direction only: a ball returned by the solver
is rounded to rationals and then decided exactly from the definition; a positive answer is therefore a proof for
that subset, and nothing is concluded from a negative one. Negative answers are in fact unreliable. Measured
instance (the run above, `expected/theorem/milp/sample_alt_k8.log`): on the 23 points of R^10 of the alternative
parametrisation (coordinates up to 3.3·10⁷), among 200 random subsets the solver answered "infeasible" for two
(masks 5234371 and 7659343) and returned for two others (4099234, 1347843) a ball that fails the exact check. All
four subsets are realised: `theorem/resolve_masks.py` prints an explicit exact ball for each (margin 1/4), and they are
among the 2^23 subsets certified exhaustively in §4.2. For the same reason the outputs of the heuristic searches
that did not find a configuration (`expected/searches/`: 9 points in R⁴, 10 points in R⁵, 6 points of R³ at fixed
depth, larger families of tests) are records of searches, not statements of non-existence: no statement of the form
"no such ball exists" or "no such point set exists" is derived from any program of this package.

The numerical value "min half-gap" printed by the MILP drivers and the particular balls found depend on the solver
version; `check_outputs.py` compares the counts, not these values.

## 7. Reference outputs, `check_outputs.py`, integrity

* `expected/<claim>/…`: the outputs stored when the computations were first run. `expected/PATH_SCRUB.md` lists the
  files that were cleaned (a directory prefix replaced by `<root>`, internal one-word labels replaced by neutral
  words, one aborted invocation removed), with the sha256 of original and cleaned copy; all other files are
  byte-identical copies.
* `expected/assembly_run/…`: outputs for which no stored original existed (the standalone verifier and the check of
  the sphere lists, the export of the point sets and certificates, the exhaustive runs of the implementation from the text for d ≤ 7, `verify_spheres.py`,
  `comonotone.py`, `fixed_radius.py`, and a few more kept for reference); they were produced with the commands of
  the Makefile when the package was assembled.
* `expected/reference_run/`: the table printed by `check_outputs.py --table` and the timings of the reference run of
  `make quick` (383.3 s); `check_outputs_full.md` and `times_full.tsv` are the corresponding files for the long
  runs of §6 that were re-run at assembly (all of them).
* `python3 check_outputs.py` compares every produced log with these files (line by line after removing run times,
  or number by number against the values of §4 and §6, which are hard-coded in it) and exits with status 1 on any
  mismatch or missing quick output. **Negative control:** `make negative-control` (after `make quick`) copies `out/`
  to `build/negative_control/out`, changes the count 8388608 to 8388607 in one produced log, and checks that the
  comparison then reports mismatches; `python3 check_outputs.py --out build/negative_control/out` exits with status 1.
* `MANIFEST.sha256` covers every file of the package (`make check-manifest`, i.e. `sha256sum -c MANIFEST.sha256`);
  `data/SHA256SUMS` covers the data files and is checked by `make quick`.

## 8. Which programs are code-independent of which

"Independent" below means: no shared module, function or data structure; the only thing in common is the input
named.

| program(s) | imports from the package | reads | independent of |
|---|---|---|---|
| `verify_standalone.py` | nothing (standard library) | a point file and a certificate file | every other program |
| `theorem/from_text.py` | nothing (standard library) | nothing (builds the points from the definitions in the text) | every other program; `fixed_radius/fixed_radius.py` is built on it |
| `theorem/milp_lib.py`, `run_shatter.py`, `sample_milp.py`, `resolve_masks.py` | each other only (scipy) | nothing in mode "printed" (own re-implementation of the point set); the field `P` of `lift_k*.json` in mode "alt" | every other program |
| `theorem/blind_structure.py`, `blind_full_exact.py`, `blind_recheck_py.py`, `load_P.py` | each other only (they share the function `sphere` that solves the triangular system; every ball is then re-evaluated from the definition) | the field `P` of `data/alt_parametrisation/lift_k*.json` | the constructor `perm_lift2.py`, `verify_local.py`, `from_text.py`, the MILP programs |
| `theorem/l1build.py`, `theorem/second_exhaustive.py` | each other only (standard library) | nothing | every other program; `fixed_radius/fixed_radius_exhaustive.py` and `spheres/chain_spheres.py` are built on `l1build.py` |
| `fixed_radius/fixed_radius_second.py` | nothing (standard library) | nothing | every other program, in particular the two other fixed-radius programs |
| `theorem/own_construction.py` | the function `sphere` of `blind_structure.py` (asserted against the closed formulas; every ball re-evaluated from the definition) | nothing | `from_text.py`, the MILP programs, everything in `alt_parametrisation/` |
| `alt_parametrisation/perm_lift2.py`, `perm_lift.py`, `perm_lift_sample.py` | `butterfly/butterfly.py` (samplers); otherwise the test file given | `butterfly_k*.json` | `verify_local.py` (they share the certificate format, not code), everything in `theorem/` |
| `alt_parametrisation/verify_local.py` | nothing (numpy) | `lift_k*.json`: points and one (centre, radius, ε) per sphere, used as hints | the constructor, everything in `theorem/` |
| `alt_parametrisation/mip_check.py` | `theorem/load_P.py` (highspy) | the field `P` | the constructor, `verify_local.py`, `milp_lib.py` (other formulation, other solver interface) |
| `small_d/verify_cert.py` / `small_d/own_verify_smalld.py` / `small_d/recheck_cert.py` | nothing | the certificate files | each other; `vclib.py`, `vc_search.py`, `product_cert.py`, `test_vc.py` (which share `vclib.py`); `small_d3.py` |
| `small_d/milp_smalld.py`, `small_d/table_plus_origin.py` | `theorem/milp_lib.py` | nothing (points typed in) | the certificates and their verifiers |
| `spheres/spheres.c`, `sphlib.py`, `verify_spheres.py`, `comonotone.py`, `test_sph.py`, `search_sph.py` | each other | `data/spheres/sph_d*.jsonl` | `spheres/own_sphere_count.py` |
| `spheres/own_sphere_count.py`, `jitter_small.py` | `theorem/load_P.py`; `jitter_small.py` also `theorem/own_construction.build` | the same configurations; the chains | `spheres.c` / `sphlib.py` |
| `spheres/chain_spheres_all_boxes.py`, `perturbation_size.py` | each other only (standard library) | nothing | all other sphere programs |
| `spheres/chain_spheres.py` | `theorem/l1build.py` (the chain) | nothing | all other sphere programs |
| `spheres/box_restriction.py`, `spheres/check_sphere_list.py` | nothing (standard library) | the configurations; a point file and a sphere list | all other sphere programs, and each other |
| `small_d/small_d_checks.py` | nothing (standard library) | `data/source_tables/`, the certificate files | every other program |
| `digit_sums/*.py`, `superadditivity/superadditivity_check.py` | nothing | nothing / three certificate files of `data/small_d/` | every other program |

Consequently the statement "the 23 points of R^10 are shattered" is checked, for the printed parametrisation, by
`own_construction.py` and `second_exhaustive.py` (both exhaustive) and by `from_text.py` (100 000 random subsets;
exhaustive for d ≤ 9), no two of which share code; and, for the alternative parametrisation, by three programs that share no code: the constructor
`perm_lift2.py`, the verifier `verify_local.py`, and the enumeration from the points alone `blind_full_exact.py`
(all exhaustive), plus the two MILP programs on samples.

## 9. Not covered by a program

* The heuristic searches (`small_d/vc_search.py`, `spheres/search_sph.py`, `butterfly/perm_indep*.py`) are shipped
  with their stored outputs but are not re-run by the Makefile (§5, last row). The configurations they found are
  inputs (`data/small_d/`, `data/spheres/`) and are verified exactly by the programs of §4.
* A certificate file for the two 23-point sets of R^10 is not stored (2^23 balls each); see §1 for the pipe.
* The sphere configurations have no shattering certificate; their spheres are listed and checked (§2.1), and that
  there are no further spheres is the result of the exhaustive counts of §4.6.
* No exhaustive verification beyond d = 10 was run.
