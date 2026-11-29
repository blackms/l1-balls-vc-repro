# Stored outputs that were cleaned

The files under `expected/` are the outputs stored when the computations were first run. Most are byte-identical
copies. In the files listed below, three kinds of changes were made and nothing else (every other byte is identical):

1. **Directory prefixes.** The absolute path of the directory that holds the interpreter environment (in a line
   printed by the shell's `time`, in front of `.venv/bin/python`) is replaced by the token `<root>`.
2. **Internal labels.** The outputs named the two lines of programs by one-word labels of the working directories
   in which they were written. These labels are replaced by neutral words: in the phrases "<label> claims" ->
   "stored count", "<label> chain" -> "alt chain", "<label>'s" -> "stored", "<label> parameters" -> "alt parameters",
   "identical to <label>/out" -> "identical to stored", "SAMPLE <label>" -> "SAMPLE alt", "d3 <label>" -> "d3 first" /
   "d3 second", and the prefix of the lines of `theorem/from_text.log` -> "from-text". In four further logs a
   reference to a section or an item of an internal draft is replaced or removed: "chain of <section>" -> "chain of
   the theorem" (`spheres/chain_spheres.log`); the words in front of "d=6..10" in two lines of
   `digit_sums/bounds_table.log`; the item label in front of "k=2" in two lines of `fixed_radius/fixed_radius_second.log`.
   The programs of the package print the neutral words, so that produced and stored lines can be compared.
3. **One aborted invocation.** `spheres/own_sphere_count.log` contained the 8 lines of an interpreter traceback
   left by an invocation that stopped on a missing input file (the point sets for d = 4, 5, which are now generated
   by `make alt-k23`); these 8 lines are removed. The counts for d = 4, 5 are in `spheres/own_sphere_count_d45.log`.

File names: three stored files carried such a label in their name and were renamed (`alt_parametrisation/params_check.log`,
`alt_parametrisation/mip/mip_k5_range.log`, `theorem/milp/sample_alt_k8.log`), as was `butterfly/family_exhaustive.log`;
`theorem/from_text.log`, `small_d/milp_smalld.log` and `small_d/table_plus_origin.log` are named after the programs
of the package that produce them, as are `theorem/second_exhaustive_k8.log`, `spheres/chain_spheres.log`,
`spheres/box_restriction*.log`, `spheres/chain_spheres_all_boxes.log`, `spheres/perturbation_size.log`,
`digit_sums/digitsum_exact.log`, `digit_sums/bounds_table.log`, `small_d/small_d_checks.log` and
`fixed_radius/fixed_radius_*.log` (the stored files had short internal names).

The originals are not part of the package; their sha256 is given so that a holder of the original files can verify
the correspondence. None of the changed lines carries a number that differs between original and cleaned copy.

| cleaned file (under `expected/`) | sha256 of the original | sha256 of the cleaned copy | lines changed | lines removed |
|---|---|---|---|---|
| `theorem/from_text.log` | `fe31a6f2d1946b2b9873403624ba496ae2e155c6f99c34fb4784f78c6c35702c` | `796d4616d66c78fd7a254af3ce0b7960a9c7a707886666f8342f0c8591c8745b` | 6 | 0 |
| `theorem/milp/sample_alt_k8.log` | `ade66b39837fd2f53fa95fdb4c3281f595c5ddf9d53f9d66c4d5dd7889b36f1a` | `6aff2a0aa4eb98a09d79c478022777942660f477cf9017e89c1d12c10a0ac5ef` | 1 | 0 |
| `alt_parametrisation/rerun_main.log` | `79cd233c19a515478d42b310b52305440aaf29737b1c46e07384a447de93b499` | `bf5a65d6a77bbc588c159fa4f8422dbbece9a8a0f2d515007c95ed0da45a346e` | 12 | 0 |
| `alt_parametrisation/params_check.log` | `ca8ed9a05a491660d5905d5988cb64d877a0e4366c9af78d2a6c068d6dedaa6b` | `5a6e551367a5dfb90919545f92690172be2f93111ac98c0e18c60597f3f227b5` | 1 | 0 |
| `digit_sums/digit_sum_check.log` | `cf6ff126517c6311aec24d47efb28ac8515cc82448f436555f194da91e9b2e76` | `010389a214d19e1704c1ec12ccf609f4291371a050faefa0b51e8f38011ea1c2` | 1 | 0 |
| `superadditivity/superadditivity_check.log` | `68278798f0e302cf12560958ac65a9e3ec620300e2b3683a0be049b00886fb5a` | `3ce01bc891f9a4acf6f797c05b05325d7079d9844129330ccb8f3a74fdbea3f5` | 3 | 0 |
| `small_d/milp_smalld.log` | `023bfc731f433de4a58311c5c8ea93f44fa66db02eaf370cb2c602c1c977292a` | `39b978c2733ff3b77b474bdfad266f328b0cb62af0f837fdbb0eacd0f95c20d1` | 2 | 0 |
| `spheres/own_sphere_count_d45.log` | `1318b0c22f4e0c3070cb6b2de343bb14554cef818c5bc7fc4c1ab839d10c6549` | `68750b12593a21841d5f5938515a9e59515199004074c85baf473550811768fe` | 2 | 0 |
| `spheres/chain_spheres.log` | `710038a207f0f463e8e6bcfffe372699deee93bf994200662aadecbe40169bca` | `26fd0f804e92eb44c062141939ae2a683f467115e4c4c2259515303941f2bc45` | 3 | 0 |
| `digit_sums/bounds_table.log` | `fc213f9d915fee32069d4b7296391b3c2a592b131d9d13f7db460bddf501f357` | `10b86ccccb4e6ae24bf19f26d6d3a0452ab256db189d4c2af8362ed8bb67e7d2` | 2 | 0 |
| `fixed_radius/fixed_radius_second.log` | `4e8eae6bc279f9faf11bef0551d658beddd23d71e0dff568f980b93f2b1fcf9b` | `24704feb0738104e58074344bd1110aafa39f5e7aae734e2d2d8485b4b0881d9` | 2 | 0 |
| `spheres/own_sphere_count.log` | `d1bf9e8dd97c372c7c8ef2e6e21071f396319e7e8000af5ff91b447eed5f19fa` | `e030f3bc1b81568ad811091e7f99cf76016b8a24232ff45c40e857c42e3cf678` | 7 | 8 |

Outputs under `expected/assembly_run/` have no stored original: they were produced with the commands of the
`Makefile` when the package was assembled (see README.md, section "Reference outputs").
