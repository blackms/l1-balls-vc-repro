# Reproducibility package -- the VC dimension of l1-balls in R^d is of order d log d
#
#   make quick              every exhaustive check for d <= 10 and all short runs; about seven minutes on one core
#   make full               quick + the sampled runs for larger d, the MILP runs, the long exhaustive runs (hours on one core)
#   make <claim>            standalone  theorem  alt  butterfly  digit-sums  superadditivity  small-d  spheres  fixed-radius
#   make <claim>-full       the long part of that claim (standalone, theorem, alt, butterfly, small-d, spheres)
#   make standalone-d10     the 2^23-ball certificates of the two 23-point sets of R^10, written to a pipe and checked by
#                           verify_standalone.py without being stored (hours; not part of make full)
#   python3 check_outputs.py                 after make quick (or make full): compare out/ with expected/ and with the
#                                            numbers of the paper; exit status 0 = every row matches
#   make negative-control   alter one number in a copy of out/ and show that check_outputs.py then fails
#   make check-manifest     verify MANIFEST.sha256
#   make clean              remove build/ and out/
#
# Recorded build line of the only compiled file (a shared library used by spheres/sphlib.py):
#       gcc -O2 -fPIC -shared -o build/libspheres.so spheres/spheres.c -lm
# The exact sphere counts use 128-bit integers and do not depend on the optimisation flags.
#
# All programs are single-threaded; OMP_NUM_THREADS=1 is exported so that the numerical libraries do not start
# threads of their own.  NPROC (default 1) is the number of worker processes of alt_parametrisation/mip_check.py.

# CC is set unconditionally (make predefines CC = cc, so "?=" would not take effect); override with  make CC=...
SHELL  := /bin/sh
PY     ?= python3
CC     = gcc
CFLAGS ?= -O2 -fPIC -shared
NPROC  ?= 1
OMP_NUM_THREADS ?= 1
export OMP_NUM_THREADS
export OPENBLAS_NUM_THREADS = 1
export MKL_NUM_THREADS = 1
export PYTHONDONTWRITEBYTECODE = 1

B := build
O := out
R := sh tools/run.sh
SAME := sh tools/same.sh
D := data
E := expected

# Seeds of the sampled runs (README.md, "Seeds").  Every sampling program takes --seed; these are the values of the
# reference run.  The programs that have a default (--seed omitted below) record it in their usage message.
SEED_OWN_K9  ?= 3
SEED_OWN_K11 ?= 4
SEED_OWN_K13 ?= 13
SEED_OWN_K16 ?= 16
SEED_OWN_K21 ?= 21
SEED_OWN_K27 ?= 27
SEED_OWN_K32 ?= 32
SEED_OWN_K45 ?= 45
SEED_MILP_PRINTED_K6 ?= 6
SEED_MILP_ALT_K8 ?= 8
SEED_MIP_K6 ?= 11
SEED_MIP_K7 ?= 12
SEED_MIP_K8 ?= 13

.PHONY: quick full build clean check negative-control check-manifest manifest data-check \
        standalone theorem alt alt-k23 butterfly digit-sums superadditivity small-d spheres fixed-radius \
        standalone-full standalone-d10 theorem-full alt-full butterfly-full small-d-full spheres-full

quick: data-check standalone butterfly alt theorem digit-sums superadditivity small-d spheres fixed-radius
	@echo "make quick finished; now run:  $(PY) check_outputs.py"

full: quick standalone-full butterfly-full theorem-full small-d-full spheres-full alt-full
	@echo "make full finished; now run:  $(PY) check_outputs.py --full"

check:
	$(PY) check_outputs.py

negative-control:
	$(PY) check_outputs.py --negative-control

check-manifest:
	sha256sum --quiet -c MANIFEST.sha256 && echo "MANIFEST.sha256: all files match"

# maintainer target: rewrite data/SHA256SUMS and MANIFEST.sha256 (every file of the package except the manifest, build/, out/)
manifest:
	cd data && find . -type f ! -name SHA256SUMS | LC_ALL=C sort | xargs sha256sum > SHA256SUMS
	find . -type f ! -path './build/*' ! -path './out/*' ! -name MANIFEST.sha256 ! -name '*.pyc' | LC_ALL=C sort | xargs sha256sum > MANIFEST.sha256
	@wc -l MANIFEST.sha256

clean:
	rm -rf build out

# ------------------------------------------------------------------------------------------- the compiled library
build: $(B)/libspheres.so

$(B)/libspheres.so: spheres/spheres.c
	@mkdir -p $(B)
	$(CC) $(CFLAGS) -o $@ $< -lm
	@echo "$(CC) $(CFLAGS) -o $@ $< -lm" > $(B)/BUILD_LINE.txt

# ------------------------------------------------------------------------------------------- data
# every file of data/points/, data/certificates/ and every sphere list of data/spheres/ is what tools/export_sets.py
# writes from the programs and input files (four programs build the printed parametrisation and must agree), and
# data/SHA256SUMS matches
data-check:
	$(R) $(O)/data/export_sets.log $(PY) tools/export_sets.py $(O)/data
	$(R) $(O)/data/sets_same.log sh -c 'set -e; for f in $(D)/points/* $(D)/certificates/* $(D)/spheres/spheres_d*.list.txt; do $(SAME) $(O)/data/$${f#$(D)/} $$f; done'
	$(R) $(O)/data/sha256.log sh -c 'cd $(D) && sha256sum --quiet -c SHA256SUMS && echo "data/SHA256SUMS: all files match"'

# ------------------------------------------------------------------------------------------- the standalone verifier
# explicit certificates (centre and radius for every subset), checked from the definition by verify_standalone.py:
# every pair data/points/NAME.txt + data/certificates/NAME.cert.txt; then the lists of circumscribed spheres
C := $(O)/standalone
standalone:
	@$(R) -n $(C)/verify_standalone.log $(C)/check_sphere_list.log $(C)/make_certificate.log $(C)/verify_standalone_alt.log
	set -e; for f in $(D)/certificates/*.cert.txt; do b=$$(basename $$f .cert.txt); \
	  $(R) -a $(C)/verify_standalone.log $(PY) verify_standalone.py $(D)/points/$$b.txt $$f; done
	set -e; for d in 2 3 4 5 6 7; do \
	  $(R) -a $(C)/check_sphere_list.log $(PY) spheres/check_sphere_list.py $(D)/points/spheres_d$${d}_n$$((d+1)).txt $(D)/spheres/spheres_d$$d.list.txt; done
	set -e; for f in vc_d6_n11_permlift vc_d7_n13_permlift; do \
	  $(R) -a $(C)/make_certificate.log $(PY) tools/make_certificate.py jsonl $(D)/alt_parametrisation/$$f.jsonl $(C)/$$f.cert.txt $(C)/$$f.points.txt; \
	  $(R) -a $(C)/verify_standalone_alt.log $(PY) verify_standalone.py $(C)/$$f.points.txt $(C)/$$f.cert.txt; done

# certificates too large to store (2^16 and 2^19 balls): written to a pipe and checked by verify_standalone.py
standalone-full:
	$(R) $(C)/stream_printed_d8.log sh -c '$(PY) tools/make_certificate.py printed 6 - | $(PY) verify_standalone.py $(D)/points/printed_d8_n16.txt -'
	$(R) $(C)/stream_alt_d8.log sh -c '$(PY) tools/make_certificate.py alt 6 - | $(PY) verify_standalone.py $(D)/points/alt_d8_n16.txt -'
	$(R) $(C)/stream_printed_d9.log sh -c '$(PY) tools/make_certificate.py printed 7 - | $(PY) verify_standalone.py $(D)/points/printed_d9_n19.txt -'
	$(R) $(C)/stream_alt_d9.log sh -c '$(PY) tools/make_certificate.py alt 7 - | $(PY) verify_standalone.py $(D)/points/alt_d9_n19.txt -'

# the two 23-point sets of R^10: 2^23 balls each
standalone-d10:
	$(R) $(C)/stream_printed_d10.log sh -c '$(PY) tools/make_certificate.py printed 8 - | $(PY) verify_standalone.py $(D)/points/printed_d10_n23.txt -'
	$(R) $(C)/stream_alt_d10.log sh -c '$(PY) tools/make_certificate.py alt 8 - | $(PY) verify_standalone.py $(D)/points/alt_d10_n23.txt -'

# ------------------------------------------------------------------------------------------- butterfly family
F := $(O)/butterfly
butterfly:
	@$(R) -n $(F)/butterfly.log $(F)/butterfly_same.log
	set -e; for k in 2 3 4 5 6 7 8; do \
	  $(R) -a $(F)/butterfly.log $(PY) butterfly/butterfly.py $$k $(F)/butterfly_k$$k.json; \
	  $(R) -a $(F)/butterfly_same.log $(SAME) $(F)/butterfly_k$$k.json $(D)/alt_parametrisation/butterfly_k$$k.json; done
	$(R) $(F)/family_exhaustive.log $(PY) butterfly/family_exhaustive.py 11

butterfly-full:
	@$(R) -n $(F)/butterfly_sample.log
	set -e; for k in 13 16 32 64; do $(R) -a $(F)/butterfly_sample.log $(PY) butterfly/butterfly_sample.py $$k 2000; done

# ------------------------------------------------------------------------------------------- alternative parametrisation
A := $(O)/alt_parametrisation
# the two point sets for d = 4, 5 (k = 2, 3), which are inputs of spheres/jitter_small.py
alt-k23:
	@$(R) -n $(A)/k23.log
	set -e; for k in 2 3; do \
	  $(R) -a $(A)/k23.log $(PY) butterfly/butterfly.py $$k $(A)/butterfly_k$$k.json; \
	  $(R) -a $(A)/k23.log $(PY) alt_parametrisation/perm_lift2.py $(A)/butterfly_k$$k.json $(A)/lift_k$$k.json; \
	  $(R) -a $(A)/k23.log $(SAME) $(A)/lift_k$$k.json $(E)/alt_parametrisation/lift_k$$k.json; \
	  $(R) -a $(A)/k23.log $(PY) alt_parametrisation/verify_local.py $(A)/lift_k$$k.json 500; done

alt: alt-k23
	@$(R) -n $(A)/perm_lift2.log $(A)/lift_same.log $(A)/verify_local.log $(A)/third_path.log
	set -e; for k in 4 5 6 7 8; do \
	  $(R) -a $(A)/perm_lift2.log $(PY) alt_parametrisation/perm_lift2.py $(D)/alt_parametrisation/butterfly_k$$k.json $(A)/lift_k$$k.json; \
	  $(R) -a $(A)/lift_same.log $(SAME) $(A)/lift_k$$k.json $(D)/alt_parametrisation/lift_k$$k.json; done
	set -e; for k in 4 5 6 7 8; do \
	  $(R) -a $(A)/verify_local.log $(PY) alt_parametrisation/verify_local.py $(D)/alt_parametrisation/lift_k$$k.json 2000; done
	$(R) -a $(A)/third_path.log $(PY) alt_parametrisation/perm_lift.py $(D)/alt_parametrisation/perm_k4_m4.json $(A)/vc_d6_n11_permlift.jsonl
	$(R) -a $(A)/third_path.log $(PY) alt_parametrisation/perm_lift.py $(D)/alt_parametrisation/butterfly_k5.json $(A)/vc_d7_n13_permlift.jsonl
	$(R) -a $(A)/third_path.log $(SAME) $(A)/vc_d6_n11_permlift.jsonl $(D)/alt_parametrisation/vc_d6_n11_permlift.jsonl
	$(R) -a $(A)/third_path.log $(SAME) $(A)/vc_d7_n13_permlift.jsonl $(D)/alt_parametrisation/vc_d7_n13_permlift.jsonl
	$(R) -a $(A)/third_path.log $(PY) alt_parametrisation/verify_cert.py $(D)/alt_parametrisation/vc_d6_n11_permlift.jsonl $(D)/alt_parametrisation/vc_d7_n13_permlift.jsonl
	$(R) $(A)/params_check.log $(PY) alt_parametrisation/params_check.py 150

alt-full:
	$(R) $(A)/perm_lift_sample_k16.log $(PY) alt_parametrisation/perm_lift_sample.py 16 3000
	$(R) $(A)/perm_lift_sample_k32.log $(PY) alt_parametrisation/perm_lift_sample.py 32 300
	$(R) $(A)/mip/mip_k5_range.log $(PY) alt_parametrisation/mip_check.py 5 range:0:200 --nproc $(NPROC) --out $(A)/mip/mip_k5_range-0-200_s0.json
	$(R) $(A)/mip/mip_k4_200.log $(PY) alt_parametrisation/mip_check.py 4 200 --seed 1 --nproc $(NPROC) --out $(A)/mip/mip_k4_200_s1.json
	$(R) $(A)/mip/mip_k4_all.log $(PY) alt_parametrisation/mip_check.py 4 all --nproc $(NPROC) --out $(A)/mip/mip_k4_all_s0.json
	$(R) $(A)/mip/mip_k6_sample.log $(PY) alt_parametrisation/mip_check.py 6 1500 --seed $(SEED_MIP_K6) --nproc $(NPROC) --out $(A)/mip/mip_k6_1500_s11.json
	$(R) $(A)/mip/mip_k7_sample.log $(PY) alt_parametrisation/mip_check.py 7 600 --seed $(SEED_MIP_K7) --nproc $(NPROC) --out $(A)/mip/mip_k7_600_s12.json
	$(R) $(A)/mip/mip_k8_sample.log $(PY) alt_parametrisation/mip_check.py 8 400 --seed $(SEED_MIP_K8) --nproc $(NPROC) --out $(A)/mip/mip_k8_400_s13.json
	$(R) $(A)/mip/mip_k5_all.log $(PY) alt_parametrisation/mip_check.py 5 all --nproc $(NPROC) --out $(A)/mip/mip_k5_all_s0.json

# ------------------------------------------------------------------------------------------- the lower bound
T := $(O)/theorem
theorem:
	@$(R) -n $(T)/from_text_all.log
	$(R) $(T)/own_construction_exhaustive.log $(PY) theorem/own_construction.py exhaustive 1 2 3 4 5 6 7 8
	$(R) $(T)/second_exhaustive.log $(PY) theorem/second_exhaustive.py 7
	$(R) $(T)/blind_full_exact.log $(PY) theorem/blind_full_exact.py 4 5 6 7 8
	$(R) $(T)/blind_structure.log $(PY) theorem/blind_structure.py
	$(R) $(T)/blind_recheck_py.log $(PY) theorem/blind_recheck_py.py 4:all 5:all 6:all
	set -e; for k in 1 2 3 4 5 6 7; do $(R) -a $(T)/from_text_all.log $(PY) theorem/from_text.py all $$k; done
	$(R) $(T)/milp_k2.log $(PY) theorem/run_shatter.py 2
	$(R) $(T)/milp_k3.log $(PY) theorem/run_shatter.py 3

theorem-full:
	@$(R) -n $(T)/own_construction_sampled.log $(T)/from_text_sample.log
	$(R) $(T)/second_exhaustive_k8.log $(PY) theorem/second_exhaustive.py 8
	$(R) -a $(T)/own_construction_sampled.log $(PY) theorem/own_construction.py sampled 16 3000 --seed $(SEED_OWN_K16)
	$(R) -a $(T)/own_construction_sampled.log $(PY) theorem/own_construction.py sampled 32 1500 --seed $(SEED_OWN_K32)
	$(R) -a $(T)/own_construction_sampled.log $(PY) theorem/own_construction.py sampled 9 2000 --seed $(SEED_OWN_K9)
	$(R) -a $(T)/own_construction_sampled.log $(PY) theorem/own_construction.py sampled 11 2000 --seed $(SEED_OWN_K11)
	$(R) -a $(T)/own_construction_sampled.log $(PY) theorem/own_construction.py sampled 13 2000 --seed $(SEED_OWN_K13)
	$(R) -a $(T)/own_construction_sampled.log $(PY) theorem/own_construction.py sampled 21 1500 --seed $(SEED_OWN_K21)
	$(R) -a $(T)/own_construction_sampled.log $(PY) theorem/own_construction.py sampled 27 1000 --seed $(SEED_OWN_K27)
	$(R) -a $(T)/own_construction_sampled.log $(PY) theorem/own_construction.py sampled 45 300 --seed $(SEED_OWN_K45)
	$(R) $(T)/blind_recheck_py_sample.log $(PY) theorem/blind_recheck_py.py 7:60000 8:60000
	$(R) -a $(T)/from_text_sample.log $(PY) theorem/from_text.py sample 8 100000
	$(R) -a $(T)/from_text_sample.log $(PY) theorem/from_text.py sample 16 3000
	$(R) -a $(T)/from_text_sample.log $(PY) theorem/from_text.py sample 32 500
	$(R) -a $(T)/from_text_sample.log $(PY) theorem/from_text.py sample 11 5000
	$(R) $(T)/milp_k4.log $(PY) theorem/run_shatter.py 4
	$(R) $(T)/milp_sample_printed_k6.log $(PY) theorem/sample_milp.py printed 6 1000 --seed $(SEED_MILP_PRINTED_K6)
	$(R) $(T)/milp_sample_alt_k8.log $(PY) theorem/sample_milp.py alt 8 200 --seed $(SEED_MILP_ALT_K8)
	$(R) $(T)/resolve_masks.log $(PY) theorem/resolve_masks.py 8 4099234 5234371 7659343 1347843
	$(R) $(T)/milp_k5.log $(PY) theorem/run_shatter.py 5

# ------------------------------------------------------------------------------------------- digit sums, table of bounds
digit-sums:
	$(R) $(O)/digit_sums/digit_sum_check.log $(PY) digit_sums/digit_sum_check.py 1000000 3000
	$(R) $(O)/digit_sums/mk_check.log $(PY) digit_sums/mk_check.py
	$(R) $(O)/digit_sums/digitsum_exact.log $(PY) digit_sums/digitsum_exact.py 6000
	$(R) $(O)/digit_sums/bounds_table.log $(PY) digit_sums/bounds_table.py

# ------------------------------------------------------------------------------------------- superadditivity
superadditivity:
	$(R) $(O)/superadditivity/superadditivity_check.log $(PY) superadditivity/superadditivity_check.py

# ------------------------------------------------------------------------------------------- small dimensions
S := $(O)/small_d
SD := $(D)/small_d
small-d:
	@$(R) -n $(S)/product_cert.log
	$(R) $(S)/verify_cert.log $(PY) small_d/verify_cert.py $(SD)/vc_d3_n6_gen_s0.jsonl $(SD)/vc_d4_n8_gen_s0.jsonl $(SD)/vc_d5_n9_product.jsonl \
	   $(SD)/vc_d4_n7_ptp_s0.jsonl $(SD)/vc_d3_n5_pt0.jsonl $(SD)/vc_d2_n3_ptp.jsonl
	$(R) $(S)/own_verify_smalld.log $(PY) small_d/own_verify_smalld.py $(SD)/vc_d3_n6_gen_s0.jsonl $(SD)/vc_d4_n8_gen_s0.jsonl \
	   $(SD)/vc_d5_n9_product.jsonl $(SD)/vc_d4_n7_ptp_s0.jsonl
	$(R) $(S)/recheck_cert.log $(PY) small_d/recheck_cert.py $(SD)/own_d3_n6_seed1.json
	$(R) -a $(S)/product_cert.log $(PY) small_d/product_cert.py $(SD)/vc_d4_n8_gen_s0.jsonl $(S)/vc_d5_n9_product.jsonl
	$(R) -a $(S)/product_cert.log $(SAME) $(S)/vc_d5_n9_product.jsonl $(SD)/vc_d5_n9_product.jsonl
	$(R) $(S)/test_vc.log $(PY) small_d/test_vc.py
	$(R) $(S)/table_plus_origin.log $(PY) small_d/table_plus_origin.py
	$(R) $(S)/milp_smalld.log $(PY) small_d/milp_smalld.py
	$(R) $(S)/small_d_checks.log $(PY) small_d/small_d_checks.py

small-d-full:
	@$(R) -n $(S)/small_d3.log
	$(R) -a $(S)/small_d3.log $(PY) small_d/small_d3.py --seed 1 --outdir $(S)
	$(R) -a $(S)/small_d3.log $(PY) small_d/recheck_cert.py $(S)/own_d3_n6_seed1.json
	$(R) -a $(S)/small_d3.log $(SAME) $(S)/own_d3_n6_seed1.json $(SD)/own_d3_n6_seed1.json

# ------------------------------------------------------------------------------------------- circumscribed spheres
H := $(O)/spheres
SP := $(D)/spheres
spheres: build alt-k23
	$(R) $(H)/verify_spheres.log $(PY) spheres/verify_spheres.py
	$(R) $(H)/own_sphere_count_table.log $(PY) spheres/own_sphere_count.py table 7
	$(R) $(H)/jitter_small.log $(PY) spheres/jitter_small.py --lift-dir $(A)
	$(R) $(H)/comonotone.log $(PY) spheres/comonotone.py 8 7
	$(R) $(H)/test_sph.log $(PY) spheres/test_sph.py
	$(R) $(H)/box_restriction.log $(PY) spheres/box_restriction.py $(SP)/sph_d2_s0.jsonl $(SP)/sph_d3_s0.jsonl $(SP)/sph_d4_s1.jsonl $(SP)/sph_d5_s1.jsonl
	$(R) $(H)/chain_spheres_all_boxes.log $(PY) spheres/chain_spheres_all_boxes.py $(H)/chain_spheres_all_boxes.lines.txt
	$(R) $(H)/perturbation_size.log $(PY) spheres/perturbation_size.py $(H)/perturbation_size.lines.txt

spheres-full:
	$(R) $(H)/own_sphere_count_jitter.log $(PY) spheres/own_sphere_count.py jitter 4 5 6
	$(R) $(H)/box_restriction_d67.log $(PY) spheres/box_restriction.py $(SP)/sph_d6_chain.jsonl $(SP)/sph_d7_chain.jsonl
	$(R) $(H)/chain_spheres.log $(PY) spheres/chain_spheres.py

# ------------------------------------------------------------------------------------------- the fixed-radius corollary
X := $(O)/fixed_radius
fixed-radius:
	$(R) $(X)/fixed_radius_exhaustive.log $(PY) fixed_radius/fixed_radius_exhaustive.py 7 8,16,32 3000
	$(R) $(X)/fixed_radius_second.log $(PY) fixed_radius/fixed_radius_second.py 5 $(X)/fixed_radius_second.lines.txt
	$(R) $(X)/fixed_radius.log $(PY) fixed_radius/fixed_radius.py 5
