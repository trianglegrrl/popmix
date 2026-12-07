# Full scale: all of AADR and the genome-wide 1000 Genomes 30x calls

TASKS.md Q6, run by `hardening/fullscale.py` on a GCP c3-standard-44 (44
vCPUs, 172 GB, pd-balanced disk), popmix 1.1.0 with the Q6 fixes, 44
threads, each step alone. Peak memory is GNU time's maximum resident set;
it counts the pages of a file read in place, so a step that reads a large
packed file shows that file's size (see the note on `g_extract_f2`).
These are the numbers in `hardening/fullscale_budget.json`, the regression
budget: `fullscale.py --budget` fails a later run on the same machine type
if a step takes more than 1.5 times the time or 1.25 times the memory.

## AADR v66.p1 1240K (TGENO; 23,089 samples, 1,233,013 SNPs)

| Step | Command | Wall | Peak memory |
|------|---------|-----:|------------:|
| a_info | `info` | 0.2 s | 0.2 GB |
| a_samples | `samples` (every sample's calls) | 85 s | 6.4 GB |
| a_convertf_packed | `convertf` to PACKEDANCESTRYMAP | 11 s | 0.5 GB |
| a_convertf_plink | `convertf` to PLINK | 12 s | 0.5 GB |
| a_convertf_vcf | `convertf` to .vcf.gz (BGZF) | 288 s | 0.4 GB |
| a_extract_f2_497 | `extract-f2`, the 497 groups of 10 or more samples | 23 s | 6.6 GB |
| a_qpadm | `qpadm` on those blocks | 0.2 s | 0.2 GB |
| a_outgroup_f3 | `outgroup-f3`, 497 x 497 | 16 s | 1.0 GB |
| a_dstat_matrix | `dstat-matrix --f4-mode`, 497 x 497 | 16 s | 1.0 GB |
| a_pca | `pca`, 3,829 present-day samples, 19,119 projected (lsqproject), 5 outlier rounds | 363 s | 7.9 GB |
| a_king | `kinship --method king`, all 23,089 samples (266M pairs) | 448 s | 35.5 GB |
| a_read | `kinship --method read`, the 19,119 ancient samples (183M pairs) | 5,992 s | 143.6 GB |
| a_admixture | `admixture -k 8`, the present-day samples | 2,568 s | 6.9 GB |
| a_dates | `dates`, ASW from YRI and CEU | 244 s | 1.4 GB |
| a_rolloff | `rolloff`, ASW from YRI and CEU | 211 s | 0.8 GB |
| a_sfs | `sfs`, YRI and CEU projected to 20 | 2 s | 1.1 GB |
| a_extract_f2_all | `extract-f2`, all 3,898 groups: refused, no SNP in all of them | 53 s | 16.8 GB |

## 1000 Genomes 30x (GRCh38, chromosomes 1-22; 3,202 samples, 61,599,150 biallelic SNPs)

| Step | Command | Wall | Peak memory |
|------|---------|-----:|------------:|
| g_populations | `populations` (the VCF header) | 0.1 s | 0.06 GB |
| g_info | `info` (counts every record) | 364 s | 0.2 GB |
| g_convertf | `convertf` VCF (30 GB) to PACKEDANCESTRYMAP (49 GB) | 447 s | 59.2 GB |
| g_samples | `samples` | 343 s | 9.7 GB |
| g_extract_f2 | `extract-f2`, the 26 populations | 61 s | 54.5 GB (finishes under a 16 GB cap, not 8) |
| g_king | `kinship --method king`, 3,202 samples | 517 s | 75.4 GB |
| g_dates | `dates`: refused, no genetic map | 7 s | 9.6 GB |
| g_pca | `pca`, 3,202 samples | stopped at 90 min (about 3.9 h projected) | 56.6 GB |

## Next to smartpca

The `a_pca` step's input and settings (all of AADR: 3,829 present-day
samples build the axes, 19,119 projected by lsqproject, 5 rounds of outlier
removal, 10 components) in EIGENSOFT 7.2.1 smartpca, alone on the same
machine with `numthreads: 44`:

| | popmix | smartpca |
|---|---:|---:|
| Wall | 363 s | 6,542 s |
| Peak memory | 7.9 GB | 8.2 GB |

The ten eigenvalues agree to 1.5e-7 relative, the 141 outliers removed are
the same samples, and the coordinates of the 22,948 samples in both agree
to 5e-5, the precision smartpca prints (6 decimals for eigenvalues, 4 for
coordinates).

## Before the Q6 fixes

| Step | Before | After |
|------|--------|-------|
| a_samples (TGENO read whole, transposed a genotype at a time) | 882 s, 33.6 GB | 85 s, 6.4 GB |
| a_convertf_vcf (plain gzip on one thread) | over 62 min, unfinished | 288 s |
| a_extract_f2_497 (TGENO read whole) | 192 s, 51 GB | 23 s, 6.6 GB |
| a_read (every pair's windows held to the end) | out of memory at 171 GB | 5,992 s, 143.6 GB |
| g_info (the VCF packed whole to count it) | 331 s, 52 GB | 364 s, 0.2 GB |
| g_dates (no genetic map, every SNP pair at 0 cM) | 15 min, 60 GB, stopped | refused in 7 s |
| all 3,898 groups at maxmiss 1 | 986 s, then "no SNP passes", 79 GB of arrays left | the refusal says why, and removes the arrays |

## Known limits

- A VCF is held whole in memory, packed (samples x SNPs / 4 bytes):
  converting the genome-wide 30x calls takes 59 GB.
- READ hands its 183M pairs to Python as a table: 68 minutes and about
  28 GB to compute, then 32 minutes and up to 144 GB to build and write the
  table.
- PCA time grows with the number of SNPs, to about 4 hours on 61.6M SNPs;
  prune SNPs in LD first.
