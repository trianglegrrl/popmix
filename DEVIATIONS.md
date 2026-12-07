# Deviations from Reference Implementations

popmix is checked against reference tools (admixtools2, DATES) on real data.
When the reference has a bug or an artefact that changes results, popmix
corrects it by default but can still reproduce the reference exactly, so
parity stays provable. This file lists every such correction and sets the
rules for adding one.

## Fixed in popmix

| ID | Reference bug | popmix default | Reproduce with |
|----|---------------|----------------|----------------|
| DATES-0001 | Mesh FFT lags wrap around | Lags with no real pairs are zero | `compat="dates-v753"` |
| DATES-0002 | Last FFT lag left unscaled | Every lag scaled | `compat="dates-v753"` |
| DATES-0003 | Fits the printed (rounded) values | Full precision | `compat="dates-v753"` |
| DATES-0004 | Counts every sample as diploid, so a pseudo-haploid call is two alleles | A pseudo-haploid call is one allele | `compat="dates-v753"` |
| ADMIXTOOLS2-0001 | qpAdm `popdrop` nested path compares siblings, not nested models | A real nested path from the full model | `compat="admixtools2-2.0.10"`; `qpadm --compat admixtools2-2.0.10` |
| ADMIXTOOLS2-0002 | Constrained qpAdm with ≥ 3 sources stops with an error | Returns the full result | nothing to reproduce |
| ADMIXTOOLS2-0003 | `joint_sfs()` drops SNPs whose allele count is not exactly an integer in floating point | Counts them | `compat="admixtools2-2.0.10"` (`joint_sfs`) |
| ADMIXTOOLS2-0004 | `write_dot()` renames nodes on edges (removes "." and "-") but declares them unrenamed | Quoted names, unchanged | `compat="admixtools2-2.0.10"` (`write_dot`); `qpgraph --dot ... --compat admixtools2-2.0.10` |
| ADMIXTOOLS2-0006 | PLINK files with chromosome codes X and Y stop with an error (`auto_only = TRUE`) | Reads them; X and Y are not autosomes | nothing to reproduce |
| ADMIXTOOLS2-0007 | A sample with no heterozygous call among the first 1,000 SNPs is pseudo-haploid, which catches diploid genomes | Pseudo-haploid only with no heterozygous call at any SNP | `pseudohaploid="admixtools2"` (`--pseudohaploid admixtools2`) |
| ADMIXTOOLS2-0010 | `fst()` given several populations leaves out of every pair each block in which any pair's FST is undefined, so a pair's FST depends on the others | A pair leaves out only its own undefined blocks | `F2Blocks.fst(..., compat="admixtools2-2.0.10")` |
| ADMIXTOOLS2-0009 | qpGraph's L-BFGS-B stops short of a minimum where a drift edge reaches 0 (a kink in the score) | The best start's weights polished by a line search on each weight | `compat="admixtools2-2.0.10"` (`qpgraph`, `find_graphs`); `qpgraph --compat admixtools2-2.0.10` |
| ADMIXTOOLS2-0008 | A statistic with no standard error gets a z anyway: rounding noise for f4(A, A; B, C), Inf from `compare_fits` | Exactly 0 where it is 0 by construction; z and p NaN when the SE is 0 | nothing to reproduce (rounding noise) |
| EIGENSOFT-0001 | smartpca reports the Tracy-Widom density as the p-value beyond its table | The tail | `compat="eigensoft-7.2.1"` |
| PLINK2-0001 | `--make-king-table` labels its two het-hom counts the wrong way round | Counts named as they are | nothing to reproduce (labels only) |
| READV2-0001 | Each jackknife window also counts the last SNP of the window before | Disjoint windows | `compat="readv2-2.01"` |
| READV2-0002 | The block jackknife never leaves out the last window | Every window left out once | `compat="readv2-2.01"` |
| READV2-0003 | The "kinship coefficient" 95% interval is that of the normalized P0 | The kinship coefficient's interval | `compat="readv2-2.01"` |

## The process

1. **Parity first.** popmix must reproduce the reference exactly before
   anything is corrected. The golden tests run in compat mode at the
   tolerances in CLAUDE.md. Never use a correction to explain away a
   mismatch you don't understand: find the cause from the reference's
   documentation and black-box output (runs on inputs built to isolate it;
   never its source: CLAUDE.md, "Provenance"), reproduce it, and only then
   decide whether to correct it.

2. **One flag per deviation.** Each tool has a compat struct with one boolean
   per quirk (`popmix_core::dates::DatesCompat`,
   `popmix_core::Admixtools2Compat`).
   - `Default` / `CORRECTED` corrects everything; this is what users get.
   - A constant named after the reference version (`DatesCompat::V753`)
     turns every flag on.
   - Python and the CLI take a single `compat="<tool>-<version>"` /
     `--compat <tool>-<version>` switch that selects that constant.

   Individual flags exist so tests can switch one quirk at a time.

3. **Four kinds of test for each deviation:**

   | Test | Shows | Example (DATES-0001) |
   |------|-------|----------------------|
   | Golden | compat mode still matches the reference output | `test_dates_v753.py` `ld_table`, `full_fit`, ... |
   | Isolation | switching only this flag changes only what it should, and everything else still equals the reference | `test_circular_fft_lags_flag_only_changes_wrapped_bins`; live `default_ld_table` |
   | Oracle | the corrected behaviour is right, judged by something independent of the quirk: another mode, brute force, an analytic case, or simulation truth | `test_corrected_mesh_matches_exact_past_the_fft_window`; live `default_vs_exact_mode` |
   | Live numbers | how much it changes real results, recorded below | table under DATES-0001 |

   Write these tests first (RED), like any other change. Isolation tests
   should predict exactly which outputs change, not just that something does.

4. **A registry entry here**, giving the ID, what the reference does (its
   observable behaviour, and the runs that show it), what popmix does by
   default, its impact, and its tests. IDs are `<TOOL>-NNNN` and are never reused. Cite the ID in code
   comments and test docstrings.

5. **Decide matched behaviours too.** When a reference behaviour looks odd
   but popmix deliberately matches it by default, record it under "Matched,
   not corrected" with the reasoning, so it isn't rediscovered later.

## DATES v753

`DatesCompat` in `crates/popmix-core/src/dates/compat.rs`;
`compat="dates-v753"` in Python, `--compat dates-v753` on the CLI.

### DATES-0001: mesh FFT lags wrap around

- **DATES:** In mesh mode (`qbin > 0`) the per-chromosome cross-correlation
  is a circular FFT of length n = 2^(⌈log₂ m⌉+1) for a window of m mesh
  cells (established from its output). Lags beyond n − m also pick up the pairs at the
  negative lag n − d: short-range pairs counted again at long distance.
- **popmix default:** Lags at or beyond m have no real pairs and are zero.
  Because n ≥ 2m, no lag below m can wrap.
- **Flag:** `circular_fft_lags`.
- **Affects:** mesh mode only, when `maxdis` is longer than n − m for some
  chromosome. It changes a tail of the LD table, from the first wrapped lag to
  `maxdis`. Exact mode (`qbin = 0`, the default) is unaffected.
- **Live numbers** (full-data fit; jackknife estimate ± SE):

  | Config | DATES exact mode (oracle) | DATES mesh = compat | popmix corrected mesh |
  |--------|---------------------------|---------------------|-----------------------|
  | chr20_22_q10 (tail from 91.5 cM) | 102.828; 104.878 ± 40.106 | 104.490; 102.157 ± 34.997 | 103.199; 104.051 ± 38.949 |
  | simulation_q10 (tail from 91.5 cM) | 45.276; 43.991 ± 8.381 | 45.295; 44.026 ± 8.344 | 45.290; 44.004 ± 8.343 |
  | aadr_french_q10 (maxdis 0.5) | not run | 130.737 ± 16.669 | unchanged, no lag wraps |

  In the chr20–22 tail, DATES's mesh gets pair counts up to 116% off from
  exact mode. The corrected mesh is at most 2.8% off, within the mesh's
  normal binning error (3.1% elsewhere).
- **Tests:**
  - `ld_decay.rs`: `test_corrected_mesh_matches_exact_past_the_fft_window`
    (oracle), `test_v753_mesh_reproduces_dates_quirks`,
    `test_circular_fft_lags_flag_only_changes_wrapped_bins` (isolation).
  - `tests/golden/test_dates_v753.py`: `default_ld_table` (isolation, live),
    `default_vs_exact_mode` (oracle, live).
  - `tests/python/test_dates.py::test_compat_changes_only_mesh_tail`.

### DATES-0002: last FFT lag left unscaled

- **DATES:** Its FFT correlation divides its output by n for lags 0 … outmax − 1 but
  not for lag outmax = min(n − 1, diffmax), which comes out n times too large.
- **popmix default:** Every lag is scaled.
- **Flag:** `unscaled_last_fft_lag`.
- **Affects:** Only one bin, and only when DATES-0001 is also in effect.
  Lag outmax holds real pairs only when wrapped pairs land there. Otherwise
  it is lag diffmax, which falls in an unreported bin. The live numbers are
  part of DATES-0001's.
- **Tests:** `ld_decay.rs`: `test_unscaled_last_lag_flag_only_changes_its_bin`
  (isolation: exactly the predicted bin changes).

### DATES-0003: fitting printed values

- **DATES:** `dates` writes the LD table as text (correlation `%12.6f`), and
  `dates_expfit` fits what it reads back. The jackknife likewise reads the
  per-chromosome estimates from `.jin` at `%9.3f`.
- **popmix default:** Fits and runs the jackknife at full precision.
- **Flag:** `fit_printed_values`.
- **Affects:** The estimates, by rounding noise. On AADR French.DG the
  full-data fit moves by 0.008 generations (AADR v66.p1; 0.002 on v62.0),
  and the jackknife, which sums the per-chromosome differences, by 0.16.
- **Tests:** The golden `full_fit`, `jackknife_by_chrom` and
  `jackknife_result` checks pass only with it on (compat). `default_result`
  checks that the full-precision result stays within DATES's reported
  precision wherever no other correction applies and this one moves the
  result less than that precision; on AADR French.DG it moves the result
  more, so the check is skipped and reports the measured shift.

### DATES-0004: every sample counted as diploid

- **DATES:** Source allele frequencies count every sample as diploid: a
  call of 0 or 2 from a pseudo-haploid sample is two copies of one allele.
  Established black-box (benchmarks/cases/dating.py's DATES case, French =
  Sardinian + Russia_Samara_EBA_Yamnaya on AADR v66.p1): popmix counted
  0.046% more pairs than DATES and fit 153.8 generations against 152.9.
  Russia_Samara_EBA_Yamnaya holds 45 pseudo-haploid samples and one diploid
  genome, I6729.DG. Leaving I6729.DG out, or adding a chromosome-23 SNP
  heterozygous in every sample so that popmix takes them all as diploid,
  makes popmix's LD table and fits identical to DATES's.
- **popmix default:** A pseudo-haploid call is one allele, as in every
  other popmix statistic (and admixtools2), so each observed allele weighs
  the same. Counting it twice weighs a pseudo-haploid sample like a diploid
  genome, though it carries half the information. In a population of one
  ploidy the two give the same frequencies.
- **Flag:** `every_sample_diploid`.
- **Affects:** Only source populations that mix pseudo-haploid and diploid
  samples. The frequencies change, and with them the SNPs that pass the
  frequency filters, the weights and every LD bin.
- **Live numbers** (bench16, chromosomes 1-22, maxdis 0.5, qbin 10; full-data
  fit; jackknife estimate ± SE): DATES = compat 152.925; 153.339 ± 22.306
  (972,605 SNPs); popmix default 153.843; 154.470 ± 22.536 (972,942 SNPs).
- **Tests:**
  - `dating.rs`: `every_sample_diploid_flag_counts_pseudohaploid_calls_as_two_alleles`
    (isolation: the flag alone gives exactly the result with every sample
    marked diploid). `genotype_matrix.rs`:
    `a_pseudohaploid_call_counts_one_allele` (the corrected count).
  - `tests/golden/test_dates_v753.py`, config `yamnaya_chr21_22_q10`
    (chromosomes 21-22 of 74 AADR v66.p1 samples, with I6729.DG among 12
    Yamnaya; `generate_yamnaya_subset.sh`): every compat check, at DATES's
    printed precision.

### Matched, not corrected

- **`mincount` is ignored.** DATES reads `mincount` but ignores it (its output is
  byte-identical with `mincount` 1, 4 or 40): a SNP is used once each source has one called
  sample. popmix defaults `min_source_count` to 1 to match. Requiring more
  samples would be defensible, but as a new deviation with its own flag and
  an oracle (e.g. simulation truth) that shows it helps.
- **Mesh drops lag 0.** Pairs within one mesh cell (under binsize/qbin
  apart) are never counted, because lag 0 also holds each SNP paired with
  itself. This affects only the first bin, which is below the fit range.
- **A bin with no SNP pair is fitted as LD 0.** On sparse data (the Q4
  pool of low-coverage ancient samples, `hardening/ancient_pool.py`)
  bins in the fit range can have no pair of SNPs called in the admixed
  population and both sources. DATES writes their LD as 0 and fits them
  (it completes a fit even with every bin empty), which pulls the decay
  toward no LD. popmix fits the same curve and warns how many fitted bins
  are empty: the curve is too sparse to date.
- **Uninitialized `numbins`.** It crashes DATES's exact mode at random but
  changes no result. It is fixed in the reference build
  (`tests/golden/dates/dates_numbins_fix.patch`), not reproduced.

### Differences in the optimizer, not deviations

DATES fits A·r^k + K by a simplex (GSL) from its own start; popmix
searches a log-spaced grid of the decay and refines every local minimum
(`docs/cleanroom/dates.md`), so it finds the global minimum of the same
squared error. Where the curve determines a date the two agree to DATES's
precision (every golden). On a noisy curve DATES's simplex can stop at a
worse local minimum. In `hardening/sweep_dates.py` on AADR v66.p1 (random
target and sources, most of them not a real admixture), fitting the LD
curve both tools compute identically:

| Configuration | popmix | DATES | Fit error, popmix | Fit error, DATES |
|---|---|---|---|---|
| dates003 (all data) | 13.91 | 164.60 | 2.28200e-6 | 2.30310e-6 |
| dates010 (all data) | 6.06 | 98.41 | 3.14342e-7 | 3.16936e-7 |
| dates019 (all data) | 6.82 | 137.59 | 2.07955e-6 | 2.08700e-6 |
| dates014 (all data) | 0.0001 | 377.04 | 7.11439e-6 | 7.13124e-6 |
| dates000 (without chromosome 2) | 19.17 | 925.99 | 1.0937e-6 | 1.1051e-6 |

(generations; fit error: mean squared error over the fitted bins). A
jackknife built from such a fit differs too: dates000's is DATES's
-810.2 ± 601.1 against popmix's 18.9 ± 10.7. The sweep counts a fit
difference as explained only when popmix's fit error is no larger than
DATES's on that curve (for a chromosome left out, the curve without it).
compat mode does not reproduce the simplex.

dates014 has no decay to date: its ancestry LD rises with distance, and
the best fit is at the lower edge of the decays searched. popmix warns
when a fit's LD rises with distance or its decay is at either edge of the
search: the date it reports is not a date. DATES prints one with no
warning.

Over the sweep's 24 configurations nothing else differs: 108 fits (all
data or a chromosome left out, in 6 configurations) are DATES's simplex
stopping above popmix's minimum, and the rest agree.

On the Q4 pool (24 configurations, admixed populations and sources of
low-coverage ancient samples among them) nothing else differs either: 183
fits and 9 jackknifes are DATES's simplex stopping above popmix's
minimum, 2 fits and 1 jackknife are on curves where the two decays' fit
errors are within 1e-3 of each other, and 6 are curves where DATES stops ("bad yreg!") and
popmix fits and warns that its fit is not a date or its curve is too
sparse to date. popmix also warns when the decay fits the curve no better
than a constant (ROLLOFF below); DATES dates such a curve. A jackknife built from left-out fits that give no date
names their chromosomes, as ROLLOFF's does.

## admixtools2

`Admixtools2Compat` in `crates/popmix-core/src/qpadm/compat.rs`;
`compat="admixtools2-2.0.10"` in Python (`qpadm`, `qpgraph`, `find_graphs`,
`F2Blocks.fst`; `joint_sfs` and `write_dot` take it too), `--compat
admixtools2-2.0.10` on the CLI (`popmix qpadm`, whose text and JSON show
the popdrop table; `qpgraph`; `sfs --joint`).

Apart from the entries below, popmix follows admixtools2 2.0.10 defaults:
`maxmiss = 0`, `poly_only = "f2"`, blocks built after filtering, blocks
weighted by length in the jackknife, FST on its own SNP set and blocks, and
qpWave/qpAdm fits by the C++ code path (`cpp = TRUE`, the default).

### ADMIXTOOLS2-0001: popdrop's nested path compares siblings

- **admixtools2:** the popdrop table is meant to follow a nested path down
  from the full model: each step drops one more source, taking the feasible
  model with the lowest χ², and is tested against the step before. Its
  output doesn't. With two or more sources, `best` marks exactly the models
  that drop one source, and nothing below full rank − 1 is ever marked.
  `dofdiff`, `chisqdiff` and `p_nested` compare those siblings with each
  other: dofdiff is always 0, so p_nested is always 0 or 1.
- **The intent is clear from classic ADMIXTOOLS.** Its qpAdm prints the
  same kind of path ("best pat"): per level, the feasible pattern with the
  best p-value, compared with the level above on 1 dof and flagged "not
  nested" when it isn't. It can go wrong too: run on Druze = Sardinian +
  Dinka + Han (8.0.2, AADR v62), it picks 100 (χ² 790) over 001 (χ² 12.7)
  at level 1, then reports level 2 as "not nested". popmix doesn't target
  classic ADMIXTOOLS; this is evidence of the intent only.
- **popmix default:** The path starts at the full model. Each step drops
  one more source, taking the feasible child with the lowest χ² (the first
  in `power_set` order on an exact tie, in place of `jitter`). It goes down
  to a single source, or stops early if no child is feasible. Each step's
  row compares it with the model it came from: `dofdiff` = 1, `chisqdiff` =
  the χ² increase, and `p_nested` its upper tail. This is a likelihood-ratio
  test of whether the source just dropped is needed. Requiring children
  makes every comparison truly nested, which classic ADMIXTOOLS's per-level
  choice doesn't guarantee.
- **Flag:** `popdrop_sibling_path`.
- **Affects:** Only `best`, `dofdiff`, `chisqdiff` and `p_nested`. Every
  model fit (χ², p, weights, feasibility) is unchanged. With one source
  there is no path: admixtools2 marks nothing, popmix marks the full model.
- **Live numbers** (`best` models; χ² difference / dof, p):

  | Model | admixtools2 2.0.10 | popmix corrected |
  |-------|--------------------|------------------|
  | Druze = Sardinian + Dinka + Han | 001 vs 010: −3.91/0, p 1; 010 vs 100: −728.41/0, p 1 | 000 → 001 (drop Han): 6.06/1, p 0.014 → 011 (Sardinian alone): 86.09/1, p 1.7e-20 |
  | French = Han + Yoruba | 01 vs 10: −7468.13/0, p 1 | 00 → 01: 629.71/1, p 5.8e-139 |
  | Papuan = Han + French | 01 vs 10: −64.29/0, p 1 | 00 → 01: 288.68/1, p 9.6e-65 |
  | French = Sardinian + Yamnaya | 01 vs 10: −0.44/0, p 1 | 00 → 01: 0.00/1, p 0.95 |
  | same, `maxmiss = 0.25` | 01 vs 10: −0.02/0, p 1 | 00 → 01: 0.01/1, p 0.94 |

  With dofdiff 0, admixtools2's p is 0 or 1 whatever the χ² difference
  (1 in every row here, where each difference is negative). The constrained
  models give the same paths as their unconstrained twins.
- **Tests:**
  - `fit.rs`: `test_corrected_popdrop_path_is_nested_and_greedy` (oracle,
    hand-built case: skips an infeasible best child and a better non-child),
    `test_corrected_popdrop_path_stops_without_a_feasible_child`,
    `test_v2_0_10_popdrop_compares_the_one_drop_siblings` (compat),
    `test_popdrop_compat_flag_only_changes_the_nested_columns` (isolation).
  - `tests/golden/test_fstats_admixtools2.py`: `qpadm_popdrop` (golden,
    compat mode); `qpadm_popdrop_corrected` (live isolation: only the nested
    columns differ from compat; live oracle: they follow the nested path
    walked independently over admixtools2's own model fits).
  - `tests/python/test_qpadm_compat.py` (the `compat` argument).

### ADMIXTOOLS2-0002: constrained qpAdm stops with three or more sources

- **admixtools2:** `qpadm(constrained = TRUE)` errors with "matrix D in
  quadratic function is not positive definite". `drop_ranks` refits every
  lower rank through `qpadm_fit` → `cpp_qpadm_weights`, which always
  computes weights. At rank r < sources − 1, x = [A 1]′ has only r + 1 rows,
  so D = x′x (sources × sources) is singular. The unconstrained `solve`
  tolerates that; quadprog doesn't. Those weights are then thrown away
  (`addweights = FALSE`): rankdrop's f4rank, dof, χ² and p come from the
  rank fit alone.
- **popmix default:** The rank tests never compute weights. Constrained
  weights are solved only at full rank, for the model and for every popdrop
  subset, where the problem is well posed. So popmix returns weights, SEs,
  rankdrop and popdrop.
- **Flag:** none. There is no admixtools2 output to reproduce.
- **Verification:** the `dg_11pop` reference for Druze = Sardinian + Dinka +
  Han (constrained) is built from the admixtools2 internals `qpadm()` uses:
  - `cpp_qpadm_weights` and `cpp_get_weights_covariance` for the weights
    and SEs;
  - `drop_pops(constrained = TRUE)` for popdrop, which runs fine;
  - `drop_ranks` run unconstrained for rankdrop, which is identical by the
    argument above.

  popmix matches all four: weights and SEs to 1e-11 relative, the model χ²
  to 2e-12, the popdrop χ² to 4e-11. The constrained
  weights are 0.9705 / 0.0295 / 0, against unconstrained 1.0078 / 0.0184 /
  −0.0262.
- **Tests:** golden `qpadm_weights`, `qpadm_fit`, `qpadm_popdrop`,
  `qpadm_popdrop_corrected` on `dg_11pop`; `fit.rs`
  `test_constrained_popdrop_with_three_sources`.

### ADMIXTOOLS2-0003: joint_sfs() drops SNPs whose count is not exactly an integer

- **admixtools2:** `joint_sfs()` leaves out every SNP whose allele count,
  frequency times sample size, is not exactly an integer in floating point
  (23/42 * 42 = 23.000000000000004). Its spectrum's total is short by
  exactly those SNPs, which a count of the input shows.
- **Effect:** admixtools2 drops 752 of 21,175 SNPs (3.6%) of `family_3pop`
  and 67,078 of 1,233,013 (5.4%) of `dg_3pop`; which ones depends only on
  the sample sizes and counts. The spectrum is distorted, not just smaller,
  because whether a count rounds badly depends on the count.
- **popmix:** counts within 1e-6 of an integer are rounded. Half counts (a
  heterozygous call in a pseudo-haploid sample) are still left out, and
  reported.
- **Also documented, not a bug in the numbers:** `joint_sfs(pref = ...)`
  stops with `could not find function "geno_to_afs"` in 2.0.10; the
  reference generator calls `packedancestrymap_to_afs()` and passes its
  result.

### ADMIXTOOLS2-0004: write_dot() renames nodes on edges but not where it declares them

- **admixtools2:** `write_dot()` writes each edge with "." and "-" removed
  from both node names (DOT does not allow them in an unquoted name), but
  declares the internal nodes (`[shape = point]`) under their unchanged
  names.
- **Effect:** population labels change (Han.DG is drawn as HanDG); two
  populations that differ only in those characters (A.B and AB) become one
  node; and an internal node with a "." in its name (n.1) is declared as
  something else (Graphviz reads `n.1` as two stray nodes, `n` and `.1`)
  while its edges use `n1`, which is drawn as a labelled ellipse instead of
  a point.
- **popmix:** quotes every name and keeps it.

### ADMIXTOOLS2-0006: PLINK chromosome codes X and Y stop f2_from_geno()

- **admixtools2:** with `auto_only = TRUE` (the default), `f2_from_geno()`
  stops with "Could not parse chromosome numbers!" when any chromosome name
  is not a number, so it cannot read a .bim with PLINK's usual codes X and
  Y (as PLINK 2 and popmix's `convertf` write them); it reads numeric codes
  (23, 24).
- **popmix:** reads X, Y, XY and MT as non-autosomes.
- **Reference:** generated from a copy of the PLINK files with numeric
  codes (`plink2 --output-chr 26`).

### ADMIXTOOLS2-0007: diploid genomes taken as pseudo-haploid

- **admixtools2:** a sample is pseudo-haploid if it has no heterozygous call
  among the first 1,000 SNPs (`cpp_packedancestrymap_ploidy`, and its PLINK
  counterpart), and its heterozygous calls then count half an allele. A
  diploid genome whose first calls happen to be homozygous is caught: in
  AADR v62.0, 9 of 17,629 samples, all high-coverage genomes, each with
  959 to 984 calls among those SNPs: HGDP00068.DG (Balochi.DG),
  HGDP00614.DG (BedouinA.DG), HGDP00612.DG (BedouinB.DG), HGDP00581.DG
  (Ignore_Druze.DG), NA18606.DG (CHB.DG), HG04056.DG (ITU.DG), and
  HG02691.DG, HG02699.DG and HG03237.DG (PJL.DG). No ancient sample is
  affected.
- **popmix:** a sample is pseudo-haploid only if it has no heterozygous call
  at any SNP (`pseudohaploid="detect"`, for `extract_f2`, `qpdstat`,
  `qp3pop`, `sample_ploidy` and the CLI commands that read genotypes; and
  the rule `read_genotypes` applies; `sfs` already did this).
  `pseudohaploid="admixtools2"` keeps the first-1,000 rule.
- **Impact:** f2 of a population holding such a sample. On AADR v66.p1, with
  NA18606.DG among CHB.DG's samples, f2(CHB.DG, Han.DG) is 0.000420873 by
  default and 0.000419073 with the admixtools2 rule (0.43%, 0.07 SE); with
  HGDP00581.DG in Druze.DG, f2(Druze.DG, Han.DG) is 0.0385412 and 0.0384821
  (0.15%, 0.16 SE). A population of that sample alone would change far more.
  Populations without it change only through the shared SNP set
  (`poly_only`), and in the AADR tests not at all. v66.p1 labels
  HGDP00581.DG Druze (v62.0 left it out, as Ignore_Druze.DG), so the
  dg_11pop admixtools2 goldens hold it; they compare with
  `pseudohaploid="admixtools2"`.
- **Tests:** isolation and oracle on small data
  (`tests/python/test_extract_f2_formats.py`: a diploid sample made
  homozygous over the first 1,000 SNPs is diploid by default, and only
  statistics with its population change), live on AADR
  (`tests/golden/test_ploidy_rule.py`: for NA18606.DG and HGDP00581.DG, only
  that genome is reclassified, only its population's statistics change, and
  the default equals counting every sample diploid).

### ADMIXTOOLS2-0008: a z without a standard error

- **admixtools2:** `f4()` computes f4(A, A; B, C) and f4(A, B; C, C), which
  are 0 by construction, as sums of f2 that cancel only up to rounding: on
  the dg_6pop f2, f4(Mbuti.DG, Han.DG; French.DG, French.DG) is
  -2.9e-20 with SE 1.1e-16 and z -0.0003, so the z is the ratio of two
  rounding errors. `compare_fits()` gives z = Inf and p = 0 when every
  bootstrap replicate has the same score difference (SE 0).
- **popmix:** such an f4 is exactly 0 in every block, so its SE is 0; and
  wherever the SE is 0 (or not finite), z and p are NaN, meaning "no
  information", rather than "no effect" (z = 0, as popmix's Rust f3 and f4
  gave) or "certain" (z = Inf, as its genotype-path statistics gave for a
  constant D). This covers f3 and f4 on f2 blocks, `qpdstat` and `qp3pop`
  on genotypes, `qpf4ratio` and `compare_fits`. The same holds for qpAdm's
  weight of a single source, 1 by construction: its SE is 0, where
  admixtools2's is rounding noise (3e-14 in 218 of the Q3 sweep's 600
  models).
- **Impact:** only statistics whose SE is 0 or rounding noise: a population
  repeated where the statistic cancels, or a statistic constant across
  blocks. Others are unchanged.
- **Tests:** `tests/python/test_z_without_se.py` (f4 with pop1 = pop2 and
  pop3 = pop4 on the dg_6pop f2, the `qpdstat` CLI, `compare_fits`); Rust
  `f3_f4::tests::z_is_nan_without_an_se`,
  `geno_fstats::tests::z_and_p_are_nan_without_an_se`.

### ADMIXTOOLS2-0009: qpGraph stops short of a zero-bound kink

- **admixtools2:** `qpgraph()` optimizes the admixture weights with R's
  `optim(method = "L-BFGS-B")` and finite-difference gradients. Where a
  fitted drift edge reaches its bound of 0 the score has a kink, and the
  difference quotient straddles it: from every start the search stops
  short. In AADR v66.p1 ancient_5pop admix1 (s -> Sardinian.DG at 0) both
  tools stop at weight 0.4502-0.4503, score 0.677125-0.677129, where a
  fine grid of fixed-weight fits puts the minimum at 0.45087, 0.677059.
- **popmix:** the best start's weights are then polished: each weight in
  turn by a golden-section search within 0.01 of it, kept
  only if the score falls, until a round gains less than 1e-12 relative
  (`qpgraph/polish.rs`). The starts in `opt`, and the weights' low/high
  range over them, stay as L-BFGS-B left them.
- **Impact:** only fits that stalled. Of the one-admixture graphs of the
  find_graphs goldens, 17 of the 4- and 5-leaf graphs score lower than
  admixtools2's and none higher; ancient_5pop admix1 reaches 0.677059.
  Fits L-BFGS-B finishes change only by rounding.
- **Tests:** `qpgraph/polish.rs` (a kinked function from the stall point),
  `tests/golden/test_fstats_admixtools2.py` `qpgraph_polished` (never worse
  than admixtools2's; ancient_5pop admix1 at the minimum) with
  `qpgraph_fit` under compat, `tests/golden/test_find_graphs_admixtools2.py`
  (parity under compat, never worse by default),
  `tests/python/test_cli_consistency.py` (`--compat` on the CLI).

### ADMIXTOOLS2-0010: a pair's FST depends on the other populations

- **admixtools2:** `fst(prefix, pop1 = pops)` on genotypes, and `fst(dir,
  pop1 = pops)` on an f2 directory read with every population (the two
  are equal to the last bit), leave out of every pair's jackknife each FST
  block in which any pair's FST is undefined: no SNP in the block where
  both of that pair's populations have two or more alleles, as happens
  with ancient pseudo-haploid samples, transversions only, small blocks or
  `maxmiss` > 0. The same pair read alone (`fst(dir, pop1 = a, pop2 = b)`)
  leaves out only its own. Found by the Q3 sweep
  (`hardening/sweep_fstats.py`): on AADR v66.p1, FST(ASW.DG,
  France_EN_MN.AG) is 0.118601 given seven populations and 0.1186083 alone;
  FST(Argentina_StraitofMagellan_100BP_Selknam.SG,
  Germany_KonigsbrunnObereKreuzstrasseBaugebiet110_EBA.SG) 0.148 given six
  and 0.2116 on that pair's own blocks.
- **popmix:** a pair leaves out only the blocks in which its own FST is
  undefined, so FST(A, B) is the same whatever other populations were
  extracted with them; it equals admixtools2's FST of the pair read alone
  (to 2.6e-12 in the sweep's cases). `F2Blocks.fst(a, b,
  compat="admixtools2-2.0.10")` (Rust `F2Blocks::fst_with` with
  `Admixtools2Compat::fst_joint_blocks`) reproduces the joint behaviour.
  There is no `fst` CLI command.
- **Impact:** FST only, and only when some block is undefined for some
  pair. In the sweep's 200 random configurations of 4 to 7 AADR
  populations (half ancient), 151 had such pairs: the median relative
  change was 9e-5, the largest several-fold.
- **Tests:** `tests/golden/test_fst_joint_admixtools2.py` (compat equals
  admixtools2 given every population; the default equals admixtools2's
  pair read alone, the oracle; `generate_fst_joint.R`); Rust
  `f2_blocks::tests::compat_drops_a_block_undefined_for_any_pair_from_every_pair`
  (isolation: only pairs whose own blocks are all defined change).

### Matched, not corrected

- **A SNP whose MAF lies on `minmaf` or `maxmaf` is kept or dropped as
  admixtools2's rounding puts it.** admixtools2 pools the alleles as
  `rowSums(afs * counts) / rowSums(counts)` (its kept SNPs equal this
  exactly, checked on two sweep cases of 845,719 and 1,066,601 SNPs): the
  products are rounded doubles, summed in long double and rounded once.
  A MAF of exactly 0.45 (rs783507: 49.5 of 110 alleles) can come out
  0.45 + 5.6e-17 and be dropped at `maxmaf = 0.45`. popmix sums the same
  products exactly and rounds once (`snp_filter.rs`, `OnceRounded`), so it
  agrees whatever the populations' order; summing in doubles one
  population at a time had kept 1 to 4 more such SNPs in 2 of 200 sweep
  cases. Test: `snp_filter::tests::a_maf_on_the_bound_is_rounded_once_as_admixtools2_rounds_it`.
- **`keepsnps` overrides every other SNP filter.** As its documentation says
  ("Overrides other SNP filtering options"), admixtools2's `extract_f2`
  keeps every listed SNP whatever `maxmiss`, `minmaf`, `maxmaf`,
  `transitions` and `transversions` say, and on chromosome X too despite
  `auto_only` (measured: 9,444 SNPs, chromosome X included, in
  `tests/golden/admixtools2/v2.0.10/snp_filters/keepsnps_maf.json` with
  `minmaf = 0.2, transitions = FALSE`); only polymorphism still applies.
  popmix's `keepsnps` (`--keep-snps`) matches, so a list made for
  admixtools2 gives the same blocks. `excludesnps` (`--exclude-snps`) is
  popmix's own, and applies with `keepsnps` (TASKS.md H1).
- **f2 and f3 with a single pseudo-haploid population.** Its one allele per
  SNP leaves its sampling bias p(1 - p)/(n - 1) unestimable, so f2 with it
  and f3 with it as the target keep its sampling variance: on the dg_6pop
  f2, f3(Chimp.REF; Mbuti.DG, Han.DG) is 0.158 with z 344, while `qp3pop`
  on genotypes gives NaN with n = 0 for such a target. popmix matches both
  values and, on f2 blocks it extracted, warns (`Warning::OneAllele`,
  TASKS.md G7); admixtools2-format f2 directories do not store what would show it
  (`tests/python/test_one_allele_warning.py`).
- **qpAdm weight SEs scale by sqrt(blocks - 1).** admixtools2's C++ path
  (`cpp_get_weights_covariance`, the default) and its R path
  (`get_weights_covariance`) scale the leave-one-out weights differently,
  by sqrt(n - 1) against (n - 1)/sqrt(n). popmix matches the default C++ path.
- **qpGraph admixture weights: the same optimizer, apart in rounding.**
  admixtools2 optimizes them with R's `optim(method = "L-BFGS-B")`
  (`fnscale` 1e-6, `maxit` 1e4, finite-difference gradients with step 1e-3)
  from `numstart` starts drawn by `runif` after `set.seed(seed)`. popmix
  does the same: R's Mersenne Twister with `set.seed`'s scrambling
  (`rcompat::RRng`, the same numbers as R for every seed) and L-BFGS-B
  written from its published description, with R's finite differences,
  scaling and stopping rules (`rcompat::optim_lbfgsb`). On bounded test
  problems it evaluates the objective the same number of times at the same
  points as R to 1e-8 and ends within 1e-10, with the same convergence code
  and message (`crates/popmix-core/tests/rcompat_golden.rs`). It is not
  bit-for-bit: R takes its dot products from its BLAS (OpenBLAS here, whose
  summation order depends on memory alignment), so the two differ in the
  last bit.

  Everything that follows from the weights is reproduced exactly: the f3
  statistics and their covariance, the edge lengths (the same quadratic
  program `qpgraph` passes to quadprog, solved exactly by an active-set
  method), the fitted f3 and the score, all within 3e-11 of admixtools2's at
  the same weights. On the qpGraph golden graphs every start (the same
  starts as admixtools2's) ends at admixtools2's score to 3e-12 and its
  weights to 3e-7, so the best fit and the low/high range over the starts
  match too.

  Over every graph admixtools2 `generate_all_graphs()` makes for 4 and 5
  `dg_6pop` populations with one or two admixtures (2871 graphs,
  `all_graphs.json`):

  | graphs | same score (1e-6) | popmix lower | admixtools2 lower |
  |---|---|---|---|
  | 4 populations, 1 admixture (84) | 84 | 0 | 0 |
  | 5 populations, 1 admixture (1485) | 1485 | 0 | 0 |
  | 4 populations, 2 admixtures (1302) | 1222 | 41 | 39 |

  On AADR v66.p1, the 80 two-admixture graphs that differ are ones whose
  score is nearly flat along a ridge of local minima; the score's own
  rounding (1e-12 to 1e-11 apart from admixtools2's, from inverting the f3
  covariance and the quadratic program) changes a finite-difference
  gradient at its eighth digit, and a path that starts identical to admixtools2's ends in a
  neighbouring minimum. The best graph is the same in every set (2.116214,
  0.00397629, 0.00113061). Before popmix used R's starts and L-BFGS-B, its
  own quasi-Newton search from its own starts agreed on 59, 1310 and 825 of
  these graphs (on AADR v62.0).
- **admixtools2 2.0.10 needs igraph 1.x for qpGraph.** It passes vertex
  sequences to `get.edge.ids()`, which igraph 2 rejects. The reference
  generator shims that one call (same vertex ids, as a plain vector) and
  records it; this affects only how the reference is produced.
- **joint_sfs() counts SNPs with missing data at their observed count.** A
  SNP where 40 of 42 alleles are observed enters the 42-allele spectrum as if
  its count were among 42. popmix's `joint_sfs` matches; `sfs` with a
  projection (dadi's method) is the spectrum for data with missing calls.
- **X and Y counted with autosomal ploidy.** admixtools2 reads every SNP and
  counts a diploid male's X as two alleles. popmix's `joint_sfs` does the
  same; `sfs` uses autosomes by default.
- **FST drops missing blocks per pair.** `fst(f2_dir, pop1, pop2)` reads one
  pair and leaves out that pair's undefined blocks; `fst(prefix)` over many
  populations leaves out a block for every pair if any pair is undefined
  there. popmix's `fst(a, b)` matches the former. The two agree whenever no
  block is undefined, as in every reference config.

- **f2 blocks with no data for some pair are dropped for every pair.** With
  `maxmiss > 0` a block can hold no SNP where two populations both have
  data; `f2_from_geno(remove_na = TRUE)` drops it for all pairs, and popmix
  does the same (`ancient_maxmiss` drops 2 of 713 blocks). So no missing
  block reaches qpWave/qpAdm, and `est_to_loo_nafix`'s zero-filling never
  applies in this pipeline.

### Interface differences

- **`qpadm(prefix)` is `--f4-snps model`.** Given a genotype prefix,
  admixtools2's `qpadm()` and `qpwave()` compute each f4 from the genotypes
  on the SNPs every population of the model has data for, monomorphic
  ones included (`allsnps = TRUE`: on each f4's own SNPs). popmix's
  `qpadm --input` extracts f2 blocks first by default, as
  `qpadm(f2_from_geno(...))` does, so that one SNP set serves every model;
  `pm.qpadm(prefix, ...)` and `--f4-snps model`/`each` give
  `qpadm(prefix)`'s numbers (`tests/golden/test_qpadm_geno_admixtools2.py`,
  TASKS.md H11). The two differ by about the noise: French.DG as Yamnaya
  and LBK gives p = 3.2e-8 on f2 blocks, 3.9e-8 on the model's SNPs and
  1.1e-7 with `allsnps`. On this path admixtools2 weights a block's
  statistics by the most SNPs any of them has there (measured; the only
  weight that reproduces its chi-squared with `allsnps = TRUE`).

- **Fewer than 2 polymorphic SNPs.** admixtools2's f-statistic
  functions stop ("There are no informative SNPs!") when the populations
  share fewer than 2 polymorphic SNPs (measured on synthetic data: 0 or 1
  refused, 2 computed). popmix computes the statistics from whatever SNPs
  there are, whose f2 blocks are then 0 or NaN (2 of 200 cases in `hardening/sweep_fstats.py`
  on the Q4 pool of low-coverage ancient samples).
- **No SNP passes the filters.** Both refuse. With `maxmiss` 0 a SNP needs
  a genotype in every population, and a handful of samples with 5,000
  SNPs each can leave no SNP that meets it; popmix's error says so and suggests
  raising `maxmiss` or leaving out the sparsest populations.

These change no number that both tools compute.

- **A target among its own sources is an error.** admixtools2's `qpadm()`
  drops the target from `left` without a word and fits the other sources
  (French.DG as Yamnaya, LBK and French.DG gives the weights of Yamnaya and
  LBK); popmix raises an error, as both tools do for a population in both
  `left` and `right` ("Duplicated pops"), since a model with its target as
  a source is a mistake rather than a request
  (`tests/golden/test_degenerate_models_admixtools2.py`, TASKS.md K4).
- **qpdstat D mode on f2 blocks is an error.** admixtools2 ignores
  `f4mode = FALSE` when given f2 blocks and returns f4; D needs genotypes.
  popmix raises an error rather than return f4 under the name D.
- **Statistics that cannot be estimated report n = 0.** admixtools2 returns
  NA for every column, `n` included (for example f3 with a single
  pseudo-haploid target, whose bias correction is 0/0 at every SNP); popmix
  returns NaN for the statistic and 0 for `n`.
- **qp3pop on f2 blocks keeps the combination order.** admixtools2 returns
  it sorted by population (a side effect of dplyr `summarize`), but keeps the
  order from genotypes and in qpdstat; popmix keeps it in every case.
- **qpadm_p at intermediate ranks has no weights.** admixtools2 solves a
  singular system for the weights of a fit at a rank between 0 and n - 1
  (armadillo warns and returns an approximate solution) and reports
  `feasible` from them; popmix returns no weights there and `feasible`
  true, as admixtools2 does when it has none. The chi-squared, degrees of
  freedom and p-value at every rank agree.
- **Tables are data frames, populations are list columns.** `qpwave_pairs`,
  `qpadm_rotate`, `rotate_models`, `qpadm_multi(full_results = FALSE)`,
  `qpadm_models` and the resampling functions return pandas data frames
  with admixtools2's rows and columns; `qpadm_p` returns one row as a dict.
  Resampling block indices (`sel`) are 0-based.
- **PLINK genetic positions in centimorgans are recognized.** admixtools2
  (and EIGENSOFT, and the Reich lab's PLINK files) read and write the third
  column of a .bim or .map in Morgans; PLINK 2 documents centimorgans.
  popmix reads Morgans too, but treats a file whose largest position is
  over 10 (no chromosome is 10 Morgans long) as centimorgans, which
  admixtools2 would take 100 times too long; it writes Morgans.
- **qpAdm and qpWave from a genotype prefix use f2 blocks.** Given a
  genotype prefix, admixtools2's `qpadm()` and `qpwave()` compute each f4
  from the genotypes on the model's SNPs (above); by default `popmix
  qpadm --input` (and `qpwave`) extract f2 blocks for the model's
  populations first, on the SNPs they all share, which is admixtools2's
  `qpadm(f2_from_geno(prefix, pops))`. popmix agrees with that exactly; the
  two admixtools2 paths differ (on 16 AADR v66.p1 populations, weights
  0.8206 and 0.8130).
- **Leaving out individuals recomputes the usual f2.** admixtools2's
  `*_resample_inds` read per-individual and per-pair counts precomputed by
  `extract_counts()` and combine them into f2 (`indpairs_to_f2blocks`), an
  estimator of its own. popmix's take a genotype prefix and recompute f2
  without each individual as `extract_f2` (admixtools2 `f2_from_geno(inds,
  pops)`) does, so they agree with admixtools2's statistics on those f2
  blocks.
- **Resampling seeds are explicit.** admixtools2's bootstrap draws from R's
  global random state, and runs qpGraph in parallel streams (furrr) unless
  given a `seed`. popmix takes the bootstrap seed as `boot_seed` (the same
  draws as admixtools2 after `set.seed(boot_seed)`) and passes `seed` to
  qpgraph.

## EIGENSOFT 7.2.1 (smartpca)

`EigensoftCompat` in `crates/popmix-core/src/pca/tracy_widom.rs`;
`compat="eigensoft-7.2.1"` in Python (`smartpca`), `--compat
eigensoft-7.2.1` on the CLI (`pca`).

### EIGENSOFT-0001: Tracy-Widom density reported as the p-value beyond the table

- **smartpca:** `gettw` (`src/nicksrc/statsubs.c`) interpolates the
  Tracy-Widom tail and density from a table on [-8, 8]. Beyond the table it
  uses the Margetis-Edelman asymptotic forms, but assigns them the wrong way
  round: `*tailp = twdensx (x); *densp = twtailx (x);`. Every eigenvalue
  with a TW statistic above 8, which is any strongly significant one, gets
  the asymptotic density as its p-value.
- **Effect:** the density is the tail times sqrt(x), so the p-value is too
  large by sqrt(TW): a factor of 5.0 for the first eigenvalue of
  `family_all` (TW 24.9; 5.6e-38 printed, 1.1e-38 correct). Such p-values
  are far below any threshold, so no conclusion changes.
- **popmix:** the asymptotic tail. `test_corrected_p_values_differ_only_beyond_the_table`
  checks that only these p-values change, by exactly 1/sqrt(TW).

### Matched, not corrected

- **Pseudo-haploid samples count as diploid.** smartpca reads genotypes 0, 1
  and 2 whatever the sample's ploidy, so a pseudo-haploid sample coded 0/2
  enters the mean and the normalization as a homozygote. popmix matches.
- **Components with eigenvalue 0.** n PCA samples span at most n - 1
  components, so asking for more gives eigenvectors with eigenvalue 0,
  whose coordinates are arbitrary (and with `lsqproject` so is every
  coordinate of the projected samples, which are fitted on all of them).
  smartpca prints them; popmix computes them too and warns which component
  is the first with eigenvalue 0.
- **Eigensolver precision.** On 10 low-coverage PCA samples (the Q4 pool)
  smartpca's eigenvectors were orthonormal and centred only to 1.8e-8, and
  two components 0.023 apart in eigenvalue differed from popmix's by up to
  6e-9 (popmix's are orthonormal to 7e-12); their eigenvalues agree to
  5e-15, since an eigenvalue's error is second order in its eigenvector's.
- **Eigenvector signs.** They are whatever the eigensolver returns (LAPACK
  `dspev` in smartpca, nalgebra in popmix), so they can differ between the
  two; the tests compare each eigenvector up to sign.
- **Projected samples are shrunk toward the origin.** A PCA sample's
  coordinates include its own noise, which helped fit the axes; a projected
  sample's do not. Both smartpca's default projection and popmix's place
  projected samples closer to the origin than PCA samples of their own
  population. With six 1000 Genomes populations in AADR v66.p1 (CEU, TSI,
  FIN, YRI, CHB, GIH; about 290 PCA samples), a projected half of each
  reaches 98% of its PCA half's spread on PC1, 95% on PC2, and 74%, 55%,
  62% and 28% on PC3-PC6 (`tests/golden/test_pca_holdout_aadr.py`); on the
  small test data, 82% on PC1. popmix keeps the projection as it is, so its
  coordinates stay smartpca's, and adds `holdout` (`--holdout`): every
  second sample of each PCA population is projected too, projected samples
  are compared with reference samples placed the same way, and each
  component's shrinkage is measured from the halves, with a warning below
  0.9. smartpca's `shrinkmode` is not documented, so popmix does not
  reproduce it.
  popmix tried a model-based correction and removed it before release: dividing
  each significant component by ρ = 1 − Σᵢ nᵢuᵢ²/λ, nᵢ a PCA sample's
  noise estimated as its diagonal less its share of the Tracy-Widom-
  significant components. It came within 5% on PC1 of the small data, but on
  the AADR panel it estimated 0.997 for PC5 and PC6 against a measured 0.62
  and 0.28, and undercorrected PC1 and PC3. Every significant component
  takes some of each sample's own noise with it, so the noise estimate came
  out too small. Estimating the noise from population mates instead gave
  0.79 against 0.82 on the small data. Measuring the shrinkage needs no
  model.

## PLINK 2 (KING-robust kinship)

Checked against PLINK v2.0.0-a.7LM (31 Dec 2025).

### PLINK2-0001: het-hom counts labeled the wrong way round

- **PLINK 2:** `--make-king-table counts cols=...,ibs1` reports
  `HET1_HOM2` and `HET2_HOM1`. `HET1_HOM2` holds the SNPs where IID2 is
  heterozygous and IID1 homozygous, the reverse of its name: for the first
  pair of `family` (IID1 NA00001, IID2 NA00000) it is 3497, and NA00000 is
  the heterozygote at 3497 of those SNPs, NA00001 at 3573.
- **Effect:** none on the kinship, which uses only their sum.
- **popmix:** `het1_hom2` is het in `id1`, hom in `id2`. The golden test
  compares it with PLINK's `HET2_HOM1`.

### Matched, not corrected

- **No heterozygote, kinship minus infinity.** KING-robust divides by the
  smaller heterozygote count; a sample with none (any pseudo-haploid sample)
  gives minus infinity, as in PLINK 2. popmix matches; READ-style kinship is
  the estimator for such samples.

### Differences, not reproduced

- **A pair's NSNP can depend on the other samples.** The Q3 sweep
  (`hardening/sweep_king.py`, PLINK v2.0.0-a.6.9LM, 40 random sets of AADR
  v66.p1 populations, 41,694 pairs) found 10 pairs, all of ancient
  samples, whose `NSNP` PLINK 2 gives one higher than popmix when other
  samples are in the run: I8216.AG and I2654.AG share 24,871 SNPs among 72
  samples and 24,870 when PLINK 2 is run on the two alone (`--keep`), as
  popmix counts them, from the same .bed. Every other count and the
  kinship agree exactly. Not reproduced: a pair's count of SNPs called in
  both is a property of the pair. The sweep checks each such pair against
  PLINK 2 run on it alone.

## READv2 (READ-style kinship)

`ReadCompat` in `crates/popmix-core/src/kinship/read.rs` (specified in
`docs/cleanroom/read.md`, from black-box runs);
`compat="readv2-2.01"` in Python (`read_kinship`), `--compat readv2-2.01`
on the CLI (`kinship --method read`). Checked against READv2 2.01
(GuntherLab/READv2 commit 73739be).

### READV2-0001: jackknife windows overlap by one SNP

- **READv2:** a window starts where a SNP's bin, ⌊position / window size⌋,
  differs from the previous SNP's, and every window but the first also
  counts the last SNP of the window before it. Runs with a single mismatch
  placed at a window's last or first SNP show it
  (`docs/cleanroom/read.md`, runs e4 to e6); the 20 Mb windows that tell
  parent-offspring from siblings do the same (e8).
- **Effect:** about one SNP in 2000 counts twice in the window SEs and the
  first-degree window shares; the genome-wide P0 and the kinship are
  unaffected.
- **popmix:** disjoint windows.

### READV2-0002: the jackknife leaves out each window but the last

- **READv2:** the leave-one-window-out replicates of its SE never leave out
  the last window, though the variance is scaled by (g − 1)/g as if all g
  were left out: a mismatch only in the last window moves the SE as if that
  window were never removed (runs e2, e4 and e5).
- **Effect:** the SE misses one of about 600 replicates. With READV2-0001,
  correcting both changes the SE by 1.6% for the median `aadr_gurgy` pair
  and by up to 28%; no relationship or first-degree type changes there.
- **popmix:** every window left out once.

### READV2-0003: the kinship interval is the normalized P0's

- **READv2:** the reported 95% interval of the kinship coefficient is the
  normalized P0 plus and minus 1.96 SE, next to a kinship coefficient that
  is 1 minus the normalized P0. For a first-degree pair with kinship 0.272
  it reports [0.714, 0.741].
- **popmix:** the interval of the kinship coefficient, 1 minus that interval
  reversed ([0.259, 0.286]).

### Matched, not corrected

- **Unweighted windows in the jackknife.** The SE is the jackknife of the
  plain mean of the 5 Mb windows' P0, not of the genome-wide P0 (which
  weights windows by their SNPs); popmix matches.
- **Unrelated pairs measured against the second-degree threshold.** For a
  pair classified unrelated, `Zdown` is its distance in SEs to the
  second-degree boundary (0.90625), not to the third-degree range (0.953125),
  presumably because third-degree pairs cannot be told apart reliably;
  popmix matches.
- **Windows by base-pair bin only.** READv2 cuts windows where the bin
  changes and ignores chromosome boundaries; on human data the bin changes
  at every chromosome boundary anyway. popmix also cuts at chromosome
  boundaries, except in compat mode.

## ADMIXTURE 1.3.0

Checked against ADMIXTURE 1.3.0 (closed source; the behaviour below is
inferred from its output).

### Matched, not corrected

- **The likelihood.** ADMIXTURE's log-likelihood has no binomial constant
  (heterozygotes are not counted twice), and P is the frequency of the
  allele the genotype files do not count. popmix matches both: at
  ADMIXTURE's printed Q and P its log-likelihood is ADMIXTURE's to the
  precision lost by printing them.
- **Bounds.** Q and P stay within [1e-5, 1 - 1e-5], as ADMIXTURE's, so
  supervised reference samples have Q 0.99999, not 1.
- **Cross-validation error.** It is half the mean deviance of the held-out
  genotypes, as ADMIXTURE reports it. ADMIXTURE's folds come from its own
  random number generator, which popmix cannot reproduce, so the errors agree
  only as closely as two random splits do: within 0.9% and 1.2% on the small
  data (K = 2, 3), 0.08% on `aadr_1kg_k3`.
- **Supervised cluster order.** Reference populations are numbered in the
  order their first sample appears, as ADMIXTURE numbers them.

### Differences in the optimizer, not deviations

popmix maximizes the same likelihood by block relaxation (a Newton step on
each sample's Q, then on each SNP's P, as ADMIXTURE) accelerated with
SQUAREM, not ADMIXTURE's quasi-Newton acceleration, and from its own random
start. Where the maximum is well defined the two agree (`family_k2`,
`aadr_1kg_k3`: Q to 1e-4). Where it is not, they can stop at different
local maxima: at K = 3 on `family` (two source populations and admixed
samples), ADMIXTURE's run ends at -794631.34 and popmix's at -794467.23.
ADMIXTURE can also stop short of a maximum: supervised on `family` its run
ends 1.15 log-likelihood units below popmix's (0.51 at K = 2, whose Q still
agrees to 1e-4), with Q up to 3.4e-4 apart; its Q is then the maximum given
its own P, as projection on that P confirms. With P fixed (projection) the
problem is convex and the two agree to the printed precision.

`hardening/sweep_admixture.py` (40 random configurations on AADR v66.p1:
2 to 5 populations, modern and ancient, K = 2 or 3; 10 unsupervised, 15
supervised, 15 projections) agrees everywhere on the likelihood (at
ADMIXTURE's Q and P) and on every projection. In 4 configurations (3
supervised, 1 unsupervised) popmix stops at a lower maximum than
ADMIXTURE, by 170 to 1,450 log-likelihood units. These are small sets of
mostly pseudo-haploid samples, where almost every Q is at a bound and
each assignment of samples to clusters is its own local maximum: popmix's
Q is the maximum at its own P, other random starts end at other maxima
(for the unsupervised one, at least 4 of 20 starts end above ADMIXTURE's), and
ADMIXTURE has one start too. With few samples, run several seeds and keep
the highest log-likelihood.

A supervised fit now also starts from the references' own allele
frequencies (each reference cluster's P is the frequency in its labelled
samples, the other samples' Q even) and keeps whichever of that fit and
the random start's ends higher: neither start is the better one on every
set (on one Q4 set the references' start ended lower). Over the Q3 sweep
this brought the configurations below ADMIXTURE from 5 to 4.

`hardening/ancient_pool.py`'s pool of real low-coverage samples (Q4:
12 single pseudo-haploid samples of 5,000 to 50,000 SNPs, 8 groups of 2 to
4 of them, a sample called from reads, 10 well-covered populations):
over 40 configurations the likelihood and every projection agree; 4
configurations (3 unsupervised, 1 supervised) stop at another local
maximum, and in 5 projections or fixed-P fits ADMIXTURE's Q has no more
likelihood than popmix's (the likelihood is flat in Q there: a sample
with 5,000 SNPs barely moves it). Found there:

- **A sample with no genotype.** ADMIXTURE refuses the data ("Please
  apply quality-control filters to remove such individuals."); popmix
  fitted the sample's Q from its start, which is no estimate. It now
  refuses too and names the samples.
- **One sample projected.** A single sample projected on a P alone gets
  the Q it gets among others (popmix projects each sample on its own);
  popmix's fit checks had asked for two samples.

## ROLLOFF (ADMIXTOOLS 7.0.2)

Checked against rolloff from ADMIXTOOLS 7.0.2, with its curves fit by
rexpfit.r's method and its weighted jackknife by dowtjack, as expfit.sh.

### Matched, not corrected

- **Bins labeled by their upper edge.** A pair at distance d goes in bin
  floor(d / binsize), written (and fit) at (bin + 1) binsize.
- **Run mode 0 weights.** (pA - pB) / sqrt(mean frequency), as rolloff
  (the source marks it "??"); run mode 1, pA - pB, is the default and the
  one tested.
- **No weight centering.** The source's comments say weights are forced to
  mean 0, and `clipwt` was meant to zero tiny weights, but neither does
  anything; popmix matches.
- **The fit is unbounded.** rexpfit.r starts nls from a DEoptim search with
  the decay in (0, 500] but nls itself is unbounded; on noisy curves it
  can leave the range, or stop anywhere along a nearly flat curve (the 4
  admixed samples of `family`, chromosomes 20-22: decays from 0.14 to 150
  generations over the full data and each chromosome left out; popmix's
  fit there is no better than a constant, p = 0.08, and it warns).
  popmix's least-squares fit searches every decay from 0.01 generations to
  the one at which the nearest fitted bin has decayed by e^-30 (6000
  generations with the first bin at 0.5 cM), so it finds nls's minimum
  wherever nls finds one (a 921-generation fit in
  `hardening/sweep_rolloff.py`, past DEoptim's 500), and it warns when the
  minimum is at either end of that range or the LD rises with distance:
  the decay reported is then not a date. The two
  agree where the curve determines a date (`aadr_asw`). There nls stops at
  its convergence tolerance on a flat ridge of the affine term and the
  amplitude: popmix's fits have a smaller squared error in every case (all
  data and each chromosome left out). On AADR v62.0 their decays agreed
  within 7.7e-6 and the jackknife within 3.4e-6; on v66.p1 the
  chromosome-left-out decays agree within 6.4e-6, but the all-data decay
  differs by 1.3e-5 (6.512929 against nls's 6.512847, the squared errors
  equal to 6 digits) and the jackknife by 6.4e-5, beyond the golden
  test's 1e-5.
- **expfit.sh's jackknife assumes chromosomes 1-22.** wtjack.pl matches
  per-chromosome fits to chromosomes 1 to 22 in order; with a subset of
  chromosomes its weights and estimates are misaligned. popmix weights each
  chromosome present by its SNPs, as wtjack.pl intends, and the reference
  is generated the same way.
- **`minparentcount` with `chithresh`.** With `chithresh` above 0 rolloff
  uses a pair of SNPs only when `minparentcount` (10) samples of each
  reference are called at both, so references of fewer samples (most
  ancient populations) leave no pairs at all. rolloff then writes zeros
  and expfit.sh's fit fails; popmix matches the filter and stops with an
  error that names it.
- **A chromosome with no pairs is not in the jackknife.** rolloff leaves
  it out, and so does popmix.

### Differences, not reproduced

Found by `hardening/sweep_rolloff.py` (24 random configurations on AADR
v66.p1: a modern admixed population, two references, chromosome subsets,
`maxdis`, `chithresh` 0 and 6, `zdipcorrmode` YES and NO), in which every
bin of every curve and every fit rexpfit.r completes agree.

- **nls fails where popmix fits.** rexpfit.r's nls stops with an error
  (a singular gradient) on some curves, so expfit.sh gives no fit for
  them and no jackknife. popmix's least squares always has a minimum. In
  the sweep this happened for 4 curves with a chromosome left out: for 3
  popmix warns that the fit is no date (LD rising with distance, or the
  minimum at the end of the decays searched) and names the chromosomes
  whose left-out fits give no date, since a jackknife built from them does
  not measure the date's error; it dates the fourth.
- **A fit no better than a constant.** rexpfit.r's nls fits a decay or
  fails; it does not ask whether the decay explains the curve. On
  `hardening/ancient_pool.py`'s pool (Q4: `--sparse`, one reference a
  low-coverage population in each of 25 configurations) nls failed on
  rolloff009's curve, 96 bins of noise (French from a single
  low-coverage sample and an ancient group, on 1,894 SNPs), where
  popmix fitted 1,668 generations with no warning: its LD decays and the
  decay is inside the search, but the fit is only 1.4% better than a
  constant. popmix now tests the fit against a constant (F on the 2
  parameters the decay adds) and warns above p = 0.05 that the decay is
  not a date (F = 0.65, p = 0.53 there; 5e-80 for ASW from YRI and CEU).
  DATES's fit is tested the same way. Over that sweep everything else
  agrees: 13 configurations, whose two sparse references share 5 to 38
  SNPs with the admixed population, stop in both (rolloff aborts; popmix
  needs 100), and nls fails on 6 left-out curves where popmix warns.
- **`zdipcorrmode: NO` is ill-conditioned.** Its statistic is a
  likelihood-ratio chi-square, a difference of log-likelihoods that nearly
  cancel: one unit in the last place of a logarithm moves a bin by up to
  4e-7, relative (measured in popmix by changing how the logarithm is
  computed; reordering the sums moves it 1e-12). popmix and rolloff
  differ there by up to 9e-8, relative, so the sweep compares these
  curves at 1e-6 of the column's largest value; `zdipcorrmode: YES`, the
  default, agrees at the golden tests' tolerance.


## ADMIXTOOLS 7.0.2 (qpAdm)

popmix's qpAdm follows admixtools2 (`qpadm()`), which is what its goldens
check. The benchmark case `classic_qpadm` (benchmarks/cases/classic.py) runs
classic qpAdm (version 1520, `allsnps: NO`, `inbreed: NO`) on the same
genotypes, with `--pseudohaploid diploid`, and the two differ beyond
qpAdm's printed precision. This is a difference of method, not a bug in
either, and popmix does not reproduce it.

### Differences, not reproduced

- **Which SNPs are used.** Established black-box on bench16 (Spain_EN =
  Turkey_N + Serbia_IronGates_Mesolithic, 7 right): classic qpAdm keeps a
  SNP when every basis statistic f4(L0, Li; R0, Rj) (L0 the target, R0 the
  first right population) can be evaluated, where a statistic with one
  factor exactly 0 (pL0 = pLi, or pR0 = pRj) counts as 0 even when the
  other factor's population has no data there. Monomorphic SNPs are kept.
  admixtools2 and popmix keep the SNPs every population has data at, less
  the monomorphic ones. The rule gives classic qpAdm's "numsnps used"
  exactly: 803,891 on the model (popmix 675,980; 725,784 with monomorphic
  SNPs), 1,074,466 with Israel_Natufian (the population with least
  coverage) left out of right, and 12,585 on chromosome 22 alone; and of
  320 SNPs of chromosome 22 that only Israel_Natufian lacks, added one at a
  time to the complete ones, it predicts which 52 qpAdm counts. Such a SNP
  adds nothing to an f4 sum but counts in its block, so it shrinks that
  block's f4 means. The rule also selects SNPs by their genotypes (left
  populations fixed for one allele), and it is not expressible with f2
  statistics, which need every population's frequency.
- **Standard errors and chi-squared.** With the SNP sets made the same (classic
  qpAdm given `badsnpname` for every SNP some population lacks: 725,784
  SNPs; popmix with `poly_only=False`), the weights agree to the printed
  precision (0.814 / 0.186; jackknife mean 0.813668, popmix 0.813619), but
  the standard error is 0.021 (error variance 434e-6) against popmix's and
  admixtools2's 0.0218, and chi-squared 12.582 against 12.631 (12.678 with
  `oracle: NO`, `diagplus: 0`). qpAdm's own jackknife and covariance
  estimate (oracle shrinkage) differ from admixtools2's.

## mergeit (AdmixTools 8.0.2)

`popmix merge` is checked against mergeit (tests/golden/formats/
generate_merge.sh), and on real files: 40 AADR genomes on chromosome 22
merged with the same people in 1000 Genomes phase 3, with file B's SNPs
renamed to AADR's at the same position, keep the same 15,620 SNPs in both
tools and differ at none of 1,249,600 genotypes, through 15,620 swapped
allele pairs, 173 A/T and C/G SNPs and 9 mismatched alleles left out
(TASKS.md Q5). `plink --bmerge` stops at the first SNP whose alleles
need reconciling and so serves only to show the SNPs PLINK would ask to
`--flip`.

### Matched, not corrected

- **Strands.** A SNP whose alleles in file B are the complement of file A's
  (A/G against T/C or C/T) is the same SNP on the other strand; it is kept
  and its genotypes counted against file A's alleles.
- **A/T and C/G SNPs are left out** (mergeit's `strandcheck`), because their
  strand cannot be told from the alleles. So is a SNP with a third allele.
  `--no-strandcheck` (`strandcheck=False`) matches mergeit's `strandcheck:
  NO`, for two files on one strand: A/T and C/G SNPs are kept and swapped
  alleles recoded like any others, and complemented alleles are no longer
  read as the other strand but left out as a mismatch
  (`tests/golden/formats/merge_ambiguous`, TASKS.md H5).
- **Monomorphic SNPs.** The unknown allele (PLINK `0`, EIGENSTRAT `X`, VCF
  `.`) is taken from the other file.

### Corrected

- **Files on different genome builds are refused.** Pairing by position
  (below) pairs unrelated SNPs when the files are on different builds, and
  the third or so whose alleles agree by chance would be merged as one SNP.
  On chromosome 22, 40 AADR (GRCh37) genomes against the same people in
  the GRCh38 1000 Genomes 30x calls disagree on the alleles of 143 of the
  374 SNPs at shared positions, and the 229 that agree agree on 39% of
  genotypes; against the GRCh38 HGDP+1kGP release (pgsc v1), 158 of 409.
  Against GRCh37 files the same people disagree at 9 of 15,629 (1000
  Genomes phase 3) and 5 of 15,435 (HGDP+1kGP) and agree on 99.9% and
  99.4% of genotypes. popmix refuses a merge whose alleles disagree at more
  than 10% of the shared SNPs (and at 10 or more), and says to lift one
  file over. mergeit pairs by name, so it keeps nothing of these files,
  whose SNPs are named by position (`22:16050075`).

### Interface differences

- **SNPs are paired by position, not name.** mergeit and PLINK pair SNPs by
  name, so the same SNP under two names (rs ID and chr:pos) is not merged.
  popmix pairs by chromosome and position; where several SNPs of file B
  share a position it takes the one with file A's name, and with none, it
  leaves the SNP out and counts it.
- **Every SNP left out is counted and printed** by reason.

## convertf (AdmixTools 8.0.2): reading .snp and .bim

Checked black-box with AdmixTools 8 convertf.

### Matched, not corrected

- **Six columns.** A `.snp` line needs its two alleles (convertf: "6
  columns required").
- **One character per allele.** An allele written with more characters
  (an indel, `AT`) is read as its first, as convertf reads it; popmix's
  formats hold single-base alleles. VCF indels are skipped instead (A7).

### Interface differences

- **A PLINK sample is named by its IID.** convertf names a sample read
  from a .fam or .pedind `FID:IID` (`1:NA00000`, and `NA00000:NA00000`
  when the two are the same) and takes its population from the phenotype
  (`Case`); popmix names it by the IID and takes the FID as its
  population, as it writes them (`tests/golden/test_convertf_pairs.py`,
  TASKS.md P5).
- **A genetic position must be a number.** convertf reads `abc` as 0 (C
  `atof`), which puts the SNP at the start of its chromosome's map; popmix
  stops with the file and line. A map of all zeros is still read, and f2
  blocks then fall back to 2 Mb of physical distance, as in admixtools2.

## convertf (AdmixTools 8.0.2): reading a text .geno

Checked black-box with AdmixTools 8 convertf on damaged copies of the
family data (hardening/torture.py, TASKS.md Q1).

### Matched, not corrected

- **A digit other than 0, 1, 2 or 9 is refused** (convertf: "bad
  character 3"), with the line.
- **More .geno lines than .snp SNPs is refused** (convertf: "too many
  lines in file"); a .snp one line short is the same file.

### Differences, not reproduced

- **A letter in a .geno is refused.** convertf reads `X` in a .geno as
  missing for every sample of that SNP, not only the one it stands for;
  popmix refuses it with the line, as it refuses other digits. Not
  reproduced: it silently drops good genotypes. popmix 1.0.0 read any
  such character as missing for its sample alone.

## PLINK 2: writing VCF

`convertf -of vcf` (and `merge -of vcf`) checked against PLINK 2's
`--export vcf` of the same genotypes made PACKEDPED by AdmixTools 8
convertf (tests/golden/formats/generate_vcf_out.sh, TASKS.md P1).

### Matched, not corrected

- **Alleles.** REF is a SNP's second allele and ALT its first, the one
  genotypes count (EIGENSTRAT column 5, PLINK A1), as PLINK 2 takes A1 for
  ALT. Neither tool knows the reference genome, so REF may not be the
  reference base; PLINK 2 says so with an INFO flag (PR), popmix writes no
  INFO.
- **Males on chromosome X.** A homozygous call is haploid (`0`, `1`) and a
  heterozygous one `0/1`, as PLINK 2 writes them.

### Differences, not reproduced

- **An unknown allele.** PLINK 2 writes the code it has (`X`) as REF,
  which the VCF specification does not allow ("other tools may not
  accept the file", PLINK 2 warns); popmix writes `N` as REF and `.` as an
  unknown ALT. Readers of SNPs (popmix's, PLINK 2 `--snps-only
  just-acgt`) skip a record whose REF is `N`. Not reproduced: the result
  would not be VCF.

## PLINK 2: reading VCF

Checked black-box with plink2 `--vcf` and AdmixTools 8 convertf
(tests/golden/formats/generate_multiallelic.sh, generate_haploid.sh).

### Matched, not corrected

- **Haploid calls are homozygous.** `1` (male chrX, for instance) counts
  as two copies of the ALT allele, `0` as none.
- **FILTER is not read.** A record that fails its filters is kept, as
  plink2 keeps it without `--var-filter`; filter the VCF first to drop it.
- **Only biallelic SNPs.** Multiallelic records, indels and symbolic
  alleles are skipped and counted (plink2 `--snps-only just-acgt
  --max-alleles 2`).
- **A genotype that is not one is refused.** In a biallelic record a GT
  holds one or two alleles, each 0, 1 or `.`; `0/1/1`, `0/5`, `10/0`,
  `A/B` or an empty GT stops popmix with the line and the sample, as an
  out-of-range allele stops plink2. popmix 1.0.0 read them as missing.
  A call with a missing allele, the half-call `./1` among them, is
  missing (plink2 refuses a half-call unless `--vcf-half-call` says
  otherwise).
