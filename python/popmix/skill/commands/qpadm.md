# popmix qpadm

qpAdm: model a target population as a mixture of source ("left")
populations, using reference ("right", outgroup) populations to tell the
sources apart. Reports the admixture weights and a chi-squared test of the
model.

## Synopsis

```text
popmix qpadm --target T --left S1,S2,... --right R1,R2,... (--input PREFIX | --f2-dir DIR)
             [--constrained | --unconstrained] [--compat admixtools2-2.0.10] [options]
             [--format text|json|tsv]
```

## Arguments and options

| Option | Type | Default | Meaning |
|--------|------|---------|---------|
| `--target` | text | required | The population modeled. |
| `--left` | text (comma-separated) | required | Source populations, at least one. |
| `--right` | text (comma-separated) | required | Right (reference) populations, at least two; the first is the basis (R0) of the f4 matrix f4(target or source, ...; R0, Rj). |
| `--constrained` / `--unconstrained` | flag | `--unconstrained` | `--constrained` keeps every weight in [0, 1] (quadratic programming), as admixtools2 `constrained = TRUE`; the default allows any weights summing to 1. |
| `--compat` | `admixtools2-2.0.10` | none (corrected) | Reproduce admixtools2's popdrop nested path (`best`), which compares siblings instead of nested models (DEVIATIONS.md ADMIXTOOLS2-0001). |
| `--alpha` | number (0 to 1) | 0.05 | Significance level: p at or below it rejects the model. |
| `--fudge` | number | 1e-4 | Regularization of the f4 covariance: this fraction of its trace is added to its diagonal (admixtools2 `fudge`). |
| `--input`, `-i` | text (path) | none | Genotype prefix. f2 blocks are extracted for exactly this command's populations, on the SNPs with data in all of them (with `--maxmiss 0`). Give this or `--f2-dir`. |
| `--f2-dir` | path (directory) | none | Read f2 blocks saved by [extract-f2](extract-f2.md) instead of genotypes; every population must be in them. The SNP set is the one extract-f2 chose. |
| `--block-size` | number | 0.05 | With `--input`: jackknife block length in Morgans. |
| `--maxmiss` | number (0 to 1) | 0 | With `--input`: keep SNPs missing in at most this fraction of the populations. |
| `--all-chromosomes` | flag | off | With `--input`: use every chromosome, not only autosomes 1-22. |
| `--pseudohaploid` | `detect`, `admixtools2`, `diploid` | `detect` | With `--input`: which samples count one allele per SNP (see [SKILL.md](../SKILL.md#things-every-command-shares); `admixtools2` reproduces ADMIXTOOLS2-0007). |
| `--transversions-only` | flag | off | With `--input`: use only transversions (drop A<->G and C<->T SNPs), for ancient DNA without UDG treatment, as admixtools2 `transitions = FALSE`. A SNP without two known bases is dropped. |
| `--transitions-only` | flag | off | With `--input`: use only transitions, as admixtools2 `transversions = FALSE`. |
| `--minmaf` | number (0-0.5) | 0 | With `--input`: drop SNPs whose minor allele frequency, the populations' alleles pooled, is below this (admixtools2 `minmaf`). |
| `--maxmaf` | number (0-0.5) | 0.5 | With `--input`: drop SNPs whose pooled minor allele frequency is above this (admixtools2 `maxmaf`). |
| `--keep-snps` | text (path) | none | With `--input`: use only the SNP IDs in this file (one per line, or a `.snp`/`.bim` file). As admixtools2 `keepsnps`, it overrides `--maxmiss`, the MAF bounds, `--transversions-only`, `--transitions-only` and the autosome restriction (chromosome X SNPs listed are used); polymorphism and `--exclude-snps` still apply. |
| `--exclude-snps` | text (path) | none | With `--input`: never use the SNP IDs in this file (popmix's own; admixtools2 has none). |
| `--keep-inds` | text (path) | none | With `--input`: use only the sample IDs in this file (one per line, or a `.ind`/`.fam` file). |
| `--exclude-inds` | text (path) | none | With `--input`: never use the sample IDs in this file (one per line, or a `.ind`/`.fam` file). |
| `--relabel` | text (path) | none | With `--input`: give samples new populations: `ID POPULATION` per line, as admixtools2 `inds`/`pops`. Population names given to the command are those after relabelling. |
| `--relabel-pops` | text (path) | none | With `--input`: rename populations: `OLD NEW` per line, applied after `--relabel` (merge two populations by giving them one name). |
| `--f4-snps` | `f2`, `model`, `each` | `f2` | With `--input`: where each f4 comes from. `f2`: f2 blocks on the SNPs every population has data for, polymorphic ones only, as admixtools2 `qpadm(f2_from_geno(...))`. `model`: from the genotypes on the SNPs every population has data for, monomorphic ones included, as admixtools2 `qpadm(prefix)`; the f2-block options (`--maxmiss`, SNP filters, sample selection) are refused with it. `each`: each f4 on the SNPs its four populations have data for, as `qpadm(prefix, allsnps = TRUE)`: more SNPs, but with much missing data admixtools2 warns of false positives. |
| `--output-prefix`, `-o` | text (path) | none | Also write `PREFIX.weights.tsv`, `PREFIX.rankdrop.tsv`, `PREFIX.popdrop.tsv` and `PREFIX.json` (full precision). |
| `--format` | `text`, `json`, `tsv` | `text` | `json`: target, sources, weights, se and z (by source), chisq, dof, p (null when untestable), feasible, n_blocks, n_snps, `assessment` (status, alpha, notes), `rankdrop` (f4rank, dof, chisq, p) and `popdrop` (one object per row, admixtools2's columns). `tsv`: one row per source with weight, se, z, chisq, dof, p, feasible, n_blocks, n_snps, at 12 significant digits. |

## Inputs and outputs

Genotypes or an f2 directory holding every population; the result on stdout:

```text
qpAdm: Simulation.1 = mix of French_1, Yoruba_1
Outgroups: French_2, Yoruba_2, French_3, Yoruba_3
50 jackknife blocks, 18721 SNPs

Admixture weights:
  source     weight        SE        z
  French_1   0.2121    0.0113     18.8
  Yoruba_1   0.7879    0.0113     69.7

Model fit: chisq=0.4262, dof=2, p=0.808
Feasible: True
=> Not rejected at alpha 0.05, with every weight in [0, 1]. That does not make
   it the model: others may fit too.

Rank tests (rankdrop):
  f4rank  dof        chisq          p
       0    6    1259.8941  5.21e-269
       1    2       0.4262      0.808

Models (popdrop; pattern 1 = source left out):
  pattern   wt  dof      chisq         p f4rank feasible  best weights
  00         0    2     0.4262     0.808      1     True  True 0.2121, 0.7879
  01         1    3  1113.8961 3.52e-241      0     True False 1.0000, NA
  10         1    3   259.4980  5.77e-56      0     True  True NA, 1.0000
```

p-values in text have 3 significant digits (`<1e-300` below double
precision); TSV and JSON carry every number at full precision. `z` is each
weight over its SE. The rank tests (admixtools2's rankdrop) test the f4
matrix of the target and sources against the right populations at each
rank: the model's own fit is the row at rank (sources - 1). With
`--output-prefix PREFIX` the tables are also written as
`PREFIX.weights.tsv`, `PREFIX.rankdrop.tsv`, `PREFIX.popdrop.tsv` (a weight
column per source) and `PREFIX.json`. For many models of a rotation, see
[qpadm-rotate](qpadm-rotate.md).

The popdrop table fits every subset of the sources: `pattern` marks with 1
each source left out, `wt` counts them; `best` marks the nested path, from
the full model down by the best fit at each size.

## Examples

```bash
# runs
popmix qpadm -i family6 --target Simulation.1 --left French_1,Yoruba_1 \
  --right French_2,Yoruba_2,French_3,Yoruba_3
popmix qpadm -i family6 --target Simulation.1 --left French_1,Yoruba_1 \
  --right French_2,Yoruba_2,French_3,Yoruba_3 --format json
popmix qpadm -i family6 --target Simulation.1 --left French_1,Yoruba_1,Simulation \
  --right French_2,Yoruba_2,French_3,Yoruba_3 --constrained --format tsv
```

```bash
# not run: needs the AADR
popmix extract-f2 -i aadr_v66p1 -o f2_eu --maxmiss 0.1 \
  --populations Spain_EN,Turkey_N,Serbia_IronGates_Mesolithic,Mbuti.DG,Onge.DG,Papuan.DG,Han.DG,Karitiana.DG,Ami.DG
popmix qpadm --f2-dir f2_eu --target Spain_EN --left Turkey_N,Serbia_IronGates_Mesolithic \
  --right Mbuti.DG,Onge.DG,Papuan.DG,Han.DG,Karitiana.DG,Ami.DG
```

## Reading the result

- **Weights** sum to 1. **Feasible: True** when all lie in [0, 1]; an
  infeasible model (a negative weight) is rejected however good its p.
- **The verdict** (`=>`) weighs p and the weights, never p alone, and is
  `assessment` in JSON (`status`, `alpha`, `notes`):
  - `Rejected at alpha 0.05`: p <= `--alpha`.
  - `Rejected: ... a weight is outside [0, 1]` (status `infeasible`).
  - `Not rejected at alpha 0.05, with every weight in [0, 1]`: the sources
    explain the target's f4 relations to these right populations. Other
    models may too; it is not "a good fit".
  - Notes under it flag a weight within 2 SE of 0 (the data may not need
    that source) and models with fewer sources, from the popdrop table,
    that are also not rejected (prefer the simplest).
  Report p, the weights and SEs, and the right populations.
- **dof** is the number of right populations minus the number of sources.
  With dof = 0 (as many right as left) there is nothing to test: p is `NA`
  in text and tsv, `null` in JSON, and the output says the model is not
  tested.
- Weight standard errors are block-jackknife SEs (`se` in JSON and tsv).

## Caveats

- chi-squared treats the jackknife covariance of the f4 statistics as
  known. With g blocks and p = (left - 1)(right - 1) statistics, chi-squared
  is inflated about (g - 1)/(g - p - 2)-fold (Hotelling's T²), so p is too
  small; popmix warns when the inflation passes 10%, when g <= p + 2, and
  below 20 blocks.
- The right populations must be differently related to the sources;
  otherwise weights are unstable (large SEs) and the test has no power.
- `--input` extracts f2 for exactly the model's populations, on the SNPs
  they all share, which is admixtools2's `qpadm(f2_from_geno(prefix,
  pops))`. admixtools2's `qpadm(prefix, ...)` uses each f4's own SNPs
  instead, which differs slightly
  ([interface differences](https://github.com/trianglegrrl/popmix/blob/main/DEVIATIONS.md#interface-differences)).
  For many models on one SNP set, use [extract-f2](extract-f2.md) once and
  `--f2-dir`.
- Constrained fits with three or more sources work, where admixtools2
  stops with an error
  ([ADMIXTOOLS2-0002](https://github.com/trianglegrrl/popmix/blob/main/DEVIATIONS.md#admixtools2-0002-constrained-qpadm-stops-with-three-or-more-sources)).
- The CLI reports the full model, its rank tests and its popdrop table,
  and [qpadm-rotate](qpadm-rotate.md) fits rotations; fits at one rank,
  rotations and model sets are in the Python API (`pm.qpadm_p`,
  `pm.qpadm_rotate`, `pm.qpadm_multi`, `pm.qpadm_models`). Their p-values
  are not corrected for testing many models: they warn with the number of
  models tested (also `table.attrs["n_models"]`), which a report should give
  with any model chosen (Harney et al. 2021). `--compat admixtools2-2.0.10`
  reproduces admixtools2's popdrop nested path
  ([ADMIXTOOLS2-0001](https://github.com/trianglegrrl/popmix/blob/main/DEVIATIONS.md#admixtools2-0001-popdrops-nested-path-compares-siblings)).
- Classic ADMIXTOOLS qpAdm uses a different SNP rule and covariance
  estimate, so its numbers differ slightly
  ([ADMIXTOOLS 7.0.2 (qpAdm)](https://github.com/trianglegrrl/popmix/blob/main/DEVIATIONS.md#admixtools-702-qpadm)).

## Reference

admixtools2 `qpadm()` (2.0.10): weights, SEs, chi-squared to 1e-6, p to
1e-4. Haak et al. 2015, Harney et al. 2021.
