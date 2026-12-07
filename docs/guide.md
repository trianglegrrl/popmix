# The popmix guide

Every command, the Python API, the file formats and the error messages,
with real output. The README has the short version; `popmix <command>
--help` documents every option.

## From a VCF to an admixture model

A complete workflow, from raw VCF files to population genetics analysis:

```bash
# Step 1: Convert VCF to PLINK format (native VCF support!)
popmix convertf \
  -i my_samples.vcf.gz \
  -o my_samples \
  -of plink

# Step 2: Merge your samples with a reference panel (e.g., AADR)
popmix merge \
  --file-a my_samples \
  --file-b /references/aadr/v66.p1/v66.p1_1240K.aadr.patch.PUB \
  --output merged_dataset \
  --output-format plink

# Step 3: See what populations are available
popmix populations merged_dataset
popmix populations merged_dataset --filter "French*"

# Step 4: Extract f2 blocks for the populations you need
popmix extract-f2 \
  -i merged_dataset \
  -o f2_blocks/ \
  --populations "MySample,French,Han,Yoruba,Mbuti"

# Step 5: Run admixture analyses
popmix qpadm \
  -i merged_dataset \
  --target MySample \
  --left "French,Han" \
  --right "Yoruba,Mbuti,Papuan"

# Step 6: Date the admixture event
popmix dates \
  -i merged_dataset \
  --admixed MySample \
  --sources French,Han
```

For quick analyses, work with VCF files directly:

```bash
# View VCF info directly
popmix info my_samples.vcf.gz

# Merge VCF with reference panel (auto-detects format)
popmix merge \
  --file-a my_samples.vcf.gz \
  --file-b /references/aadr/v66.p1/v66.p1_1240K.aadr.patch.PUB \
  --output merged \
  --output-format plink
```

## Input File Formats

Popmix reads 7 genotype file formats. Most formats name a dataset by its **prefix**, the path its files share. A VCF takes its full path, extension included.

### VCF (Variant Call Format)

Standard format from variant callers: plain text (`.vcf`), or compressed (`.vcf.gz`, `.vcf.bgz`; BGZF is decompressed on several threads). A `.vcf.gz` that popmix writes is BGZF, compressed on several threads, so `bcftools index` and `tabix` take it. Popmix does not read BCF: convert it with `bcftools view -Oz -o out.vcf.gz in.bcf`. It refuses a sites-only VCF (no sample columns), which holds no genotypes.

Popmix reads only biallelic SNPs; it skips indels, multiallelic sites and symbolic alleles, and a warning counts them. It reads a gVCF (GATK, DeepVariant) too: a variant site such as `A G,<*>` is the SNP A/G, a call of the `<*>` or `<NON_REF>` placeholder is no call, and reference blocks are skipped and counted separately.

A VCF can hold a sample named with a space (`John Doe`), but a .fam, .ind or .ped cannot, since their columns split on whitespace: convertf refuses it, and `bcftools reheader -s` renames it. A sample file names each sample once (by ID in a .ind or VCF header, by family and ID in a .fam or PED); popmix refuses a sample listed twice, which it would count twice. Sample files (.fam, .ind) must be UTF-8; popmix refuses one in Latin-1 at its first bad line (convert it with `iconv -f latin1 -t utf-8`).

```bash
# VCF uses full path (with extension)
popmix info my_data.vcf.gz
popmix convertf -i my_data.vcf -o my_data_plink -of plink
```

Note: VCF files carry no population labels, so each sample's population defaults to its sample ID. You'll usually merge with a reference panel that has population labels.

### EIGENSTRAT (text)

Dense text format with one line per SNP. Files: `.geno`, `.snp`, `.ind`

```
# example.geno - one char per sample (0/1/2/9 for missing)
210012
110022
...

# example.snp - SNP metadata
rs1234  1  0.001  100000  A  G
rs5678  1  0.002  200000  C  T

# example.ind - sample metadata
Sample1  M  French
Sample2  F  Yoruba
```

### PACKEDANCESTRYMAP (binary)

Binary EIGENSTRAT: the same `.snp` and `.ind` files, with a packed binary `.geno` that opens with a "GENO" header.

### TGENO (binary, by sample)

PACKEDANCESTRYMAP's packed genotypes stored sample by sample, so reading a
few samples reads only their records. The AADR uses it from v66 on (`.geno`
with a "TGENO" header, `.snp`, `.ind`).

### PLINK / PACKEDPED (binary)

Standard PLINK format. Files: `.bed`, `.bim`, `.fam`

```bash
# Widely used, supported by PLINK, ADMIXTOOLS, etc.
data.bed  # Binary genotypes
data.bim  # SNP info (chr, id, cm, bp, a1, a2)
data.fam  # Sample info (fid, iid, pid, mid, sex, pheno)
```

### PED (text)

Text PLINK format. Files: `.ped`, `.map`, `.pedind`

### ANCESTRYMAP (one genotype per line)

One line per SNP and sample: the count of the SNP's first allele (as in
EIGENSTRAT), `-1` for a missing call, as AdmixTools convertf writes it.
Files: `.ancestrymapgeno`, `.snp`, `.ind`

```
# example.ancestrymapgeno - one line per genotype
rs1234  Sample1  2
rs1234  Sample2  1
rs5678  Sample1  -1
```

### Auto-Detection

Popmix auto-detects the format from file extensions:
- `.vcf`, `.vcf.gz` or `.vcf.bgz` → VCF (give its full path; a bare prefix
  finds it only when no PLINK, PED, ANCESTRYMAP or `.geno` file shares that prefix)
- `.bed` present → PLINK
- `.ped` present → PED
- `.ancestrymapgeno` present → ANCESTRYMAP
- `.geno` with "TGENO" header → TGENO
- `.geno` with "GENO" header → PACKEDANCESTRYMAP
- `.geno` text → EIGENSTRAT

## CLI Commands

| Command | What |
|---------|------|
| `admixture` | Ancestry proportions with K ancestral populations, as ADMIXTURE. |
| `calibrate-f4` | How often f4(pop1, pop2; pop3, pop4) is significantly non-zero over simulated REPLICATES. |
| `calibrate-qpadm` | How often one qpAdm model is rejected over simulated REPLICATES. |
| `convertf` | Convert between genotype file formats. |
| `dates` | Estimate the date of admixture with DATES. |
| `dstat-matrix` | Matrix of D- (or f4-) statistics for every pair X, Y of populations. |
| `extract-f2` | Extract f2 blocks from genotype data, as admixtools2's extract_f2(). |
| `f2` | Compute the f2 statistic between two populations. |
| `f3` | Compute the f3 statistic (admixture test). |
| `f4` | Compute the f4 statistic f4(pop1, pop2; pop3, pop4). |
| `find-graphs` | Search for the admixture graphs that best fit the data. |
| `info` | Show dataset information. |
| `install-skill` | Install the popmix agent skill (SKILL.md and one file per command) for Claude Code. |
| `kinship` | Kinship for every pair of samples: KING-robust or READ-style. |
| `merge` | Merge two genotype datasets. |
| `outgroup-f3` | Matrix of outgroup f3(outgroup; A, B) for every pair of populations. |
| `pca` | Principal component analysis as EIGENSOFT smartpca, with projection. |
| `populations` | List all populations in a dataset with sample counts. |
| `qp3pop` | f3-statistics f3(pop1; pop2, pop3) for many combinations, as admixtools2 qp3pop. |
| `qpadm` | Estimate admixture weights with qpAdm. |
| `qpadm-rotate` | Fit every qpAdm model of a rotation (admixtools2 qpadm_rotate). |
| `qpdstat` | f4- or D-statistics f(pop1, pop2; pop3, pop4) for many combinations, as admixtools2 qpdstat. |
| `qpgraph` | Fit an admixture graph, as admixtools2 qpgraph does. |
| `qpwave` | Count streams of ancestry with qpWave. |
| `rolloff` | ROLLOFF: date admixture from the decay of weighted LD correlation (ADMIXTOOLS). |
| `samples` | Each sample's coverage: SNPs called, heterozygosity and ploidy. |
| `sfs` | Site-frequency spectrum, as dadi (projected) or admixtools2 joint_sfs(). |

`popmix <command> --help` documents every option; the sections below cover
the most used commands. Their outputs are real runs on `aadr_v66p1`: the 27
populations of AADR v66.p1 that the tests use, labelled by data type
(`French.DG`) and built by `tests/golden/aadr/build_aadr_v66p1.py`.
`tests/golden/test_readme_examples.py` checks that each command still
prints the output shown here and in the README.

### `popmix info`

Display dataset information.

```bash
popmix info aadr_v66p1
```

**Output:**
```
Dataset: aadr_v66p1
Format: packedancestrymap
Samples: 1201
SNPs: 1233013
Populations: 27
  - Germany_HalberstadtSonntagsfeld_EN_LBK.AG
  - England_MIA.AG
  - Russia_Samara_EBA_Yamnaya.AG
  - Czechia_EBA_CordedWare.AG
  - France_Yonne_N.AG
  ... and 22 more

Tip: Use --populations to show all populations with counts
```

The populations come in the order of the `.ind` file; `popmix info
aadr_v66p1 --populations` lists every one with its sample count.

### `popmix populations`

List all populations in a dataset with sample counts.

```bash
popmix populations aadr_v66p1
```

**Output:**
```
Populations in aadr_v66p1 (27 total):

Population                               Samples
--------------------------------------------------
TSI.DG                                      107
CHB.DG                                      103
YRI.DG                                      102
...
Dinka.DG                                      1

Tip: Use --filter "pattern*" to search
Tip: Specify populations with: --populations "TSI.DG,CHB.DG,YRI.DG"
```

```bash
popmix populations aadr_v66p1 --filter "French*"
```

**Output:**
```
Populations in aadr_v66p1 (1 matched):

Population                               Samples
--------------------------------------------------
French.DG                                    31
```

`--format json` gives the list as JSON.

### `popmix merge`

Merge two genotype datasets, keeping only the SNPs present in both. Here
on two small EIGENSTRAT files (`tests/fixtures/merge_a` and `merge_b`):

```bash
popmix merge --file-a my_samples --file-b reference --output merged --output-format plink
```

**Output:**
```
File A format (auto-detected): EIGENSTRAT
File B format (auto-detected): EIGENSTRAT
Output format: plink
Merging my_samples + reference -> merged...

Merge complete:
  SNPs in file A: 5
  SNPs in file B: 4
  SNPs in common: 3
  Samples in file A: 2
  Samples in file B: 1
  Total samples: 3

Output files written to merged
```

Popmix reconciles alleles as AdmixTools `mergeit` does: it recodes swapped
alleles, complements a SNP reported on the other strand, fills in the
unknown allele of a monomorphic SNP (PLINK `0`, EIGENSTRAT `X`), and leaves
out A/T, C/G and third-allele SNPs. When it swaps, complements or leaves
out alleles, the summary counts those SNPs too.

SNPs are paired by chromosome and position, so both files must be on one
genome build. Files on different builds (GRCh37 and GRCh38) pair unrelated
SNPs that happen to share a coordinate, and about a third of those disagree
on their alleles; files on one build disagree at well under 1%. When more
than 10% of the shared SNPs disagree, merge stops with an error rather
than write the SNPs that agree by chance. Lift one file over to the other's
build (UCSC liftOver, or the `+liftover` plugin for bcftools) and merge
again.

### `popmix extract-f2`

Extract f2 blocks for downstream analyses: the recommended first step for large datasets.

```bash
popmix extract-f2 \
  -i /path/to/genotypes \
  -o f2_blocks/ \
  --populations French,Yoruba,Han,Mbuti \
  --block-size 0.05
```

**Options:**
| Option | Default | Description |
|--------|---------|-------------|
| `--input`, `-i` | required | Input genotype prefix |
| `--output`, `-o` | required | Output directory |
| `--populations` | all but `Ignore` | Comma-separated population list |
| `--block-size` | 0.05 | Block size in Morgans |
| `--auto-only` | true | Use only autosomal SNPs |

### `popmix f2`

Compute f2 statistic (genetic drift) between two populations.

```bash
popmix f2 -i aadr_v66p1 --pop1 French.DG --pop2 Yoruba.DG
```

**Output:**
```
f2(French.DG, Yoruba.DG):
  Estimate: 0.054374
  Std Error: 0.000393
  Z-score: 138.427  (p = 0)
  N SNPs: 1046394
```

```bash
popmix f2 -i aadr_v66p1 --pop1 French.DG --pop2 Yoruba.DG --format json
```

**Output:**
```json
{
  "est": 0.05437365580582565,
  "se": 0.0003927970713996346,
  "z": 138.42683605577471,
  "p": 0.0,
  "n_snps": 1046394
}
```

```bash
popmix f2 -i aadr_v66p1 --pop1 French.DG --pop2 Yoruba.DG --format tsv
```

**Output:**
```
pop1	pop2	est	se	z	p	n_snps
French.DG	Yoruba.DG	0.054374	0.000393	138.427	0	1046394
```

### `popmix f3`

Compute the f3 statistic (admixture test). A **negative f3** indicates the target is admixed.

```bash
popmix f3 -i aadr_v66p1 --target French.DG --source1 Russia_Samara_EBA_Yamnaya.AG --source2 Germany_HalberstadtSonntagsfeld_EN_LBK.AG
```

**Output:**
```
f3(French.DG; Russia_Samara_EBA_Yamnaya.AG, Germany_HalberstadtSonntagsfeld_EN_LBK.AG):
  Estimate: -0.001535
  Std Error: 0.000096
  Z-score: -16.064  (p = 4.53e-58)
  N blocks: 713
  => Significant admixture signal (z < -3)
```

### `popmix f4`

Compute the f4 statistic f4(pop1, pop2; pop3, pop4), nonzero when gene flow
makes the two branches share drift. For the D-statistic, use `qpdstat --d-mode`.

```bash
popmix f4 -i aadr_v66p1 --pop1 Mbuti.DG --pop2 French.DG --pop3 Russia_Samara_EBA_Yamnaya.AG --pop4 Germany_HalberstadtSonntagsfeld_EN_LBK.AG
```

**Output:**
```
f4(Mbuti.DG, French.DG; Russia_Samara_EBA_Yamnaya.AG, Germany_HalberstadtSonntagsfeld_EN_LBK.AG):
  Estimate: 0.001193
  Std Error: 0.000188
  Z-score: 6.361  (p = 2e-10)
  N blocks: 713
  => |z| > 3: rejects the tree ((Mbuti.DG, French.DG), (Russia_Samara_EBA_Yamnaya.AG, Germany_HalberstadtSonntagsfeld_EN_LBK.AG))
```

### `popmix qpadm`

Estimate admixture proportions from source populations.

```bash
popmix qpadm \
  -i aadr_v66p1 \
  --target French.DG \
  --left Russia_Samara_EBA_Yamnaya.AG,Germany_HalberstadtSonntagsfeld_EN_LBK.AG \
  --right Mbuti.DG,Han.DG,Papuan.DG,Karitiana.DG,Ulchi.DG
```

**Output:**
```
qpAdm: French.DG = mix of Russia_Samara_EBA_Yamnaya.AG, Germany_HalberstadtSonntagsfeld_EN_LBK.AG
Outgroups: Mbuti.DG, Han.DG, Papuan.DG, Karitiana.DG, Ulchi.DG
710 jackknife blocks, 1005983 SNPs

Admixture weights:
  source                                      weight        SE        z
  Russia_Samara_EBA_Yamnaya.AG                0.4185    0.0275     15.2
  Germany_HalberstadtSonntagsfeld_EN_LBK.AG   0.5815    0.0275     21.1

Model fit: chisq=37.7305, dof=3, p=3.22e-08
Feasible: True
=> Rejected at alpha 0.05: the sources do not explain the target's f4 relations
   to the right populations.

Rank tests (rankdrop):
  f4rank  dof        chisq          p
       0    8     673.8981  2.97e-140
       1    3      37.7305   3.22e-08

Models (popdrop; pattern 1 = source left out):
  pattern   wt  dof      chisq         p f4rank feasible  best weights
  00         0    3    37.7305  3.22e-08      1     True  True 0.4185, 0.5815
  01         1    4   434.3187  1.07e-92      0     True False 1.0000, NA
  10         1    4   196.3585  2.28e-41      0     True  True NA, 1.0000
```

Two sources are not enough here: present-day French also carry
hunter-gatherer ancestry that the model leaves out. Popmix never calls a
model that is not rejected a good fit: its verdict weighs p (`--alpha`),
whether every weight is in [0, 1], weights within 2 SE of 0, and simpler
models in the popdrop table that also fit (`QpAdmResult.assess()` in
Python).

`z` is each weight over its SE. The rank tests are admixtools2's rankdrop,
and the popdrop table fits every subset of the sources (admixtools2's
`popdrop`); `--compat admixtools2-2.0.10` reproduces admixtools2's nested
path (`best`), which compares siblings rather than nested models
(DEVIATIONS.md). `--output-prefix` also writes every table as TSV and JSON
at full precision.

### `popmix qpwave`

Test how many streams of ancestry relate the left populations, as seen from the right ones.

```bash
popmix qpwave \
  -i aadr_v66p1 \
  --left French.DG,Sardinian.DG,Basque.DG \
  --right Mbuti.DG,Han.DG,Papuan.DG,Karitiana.DG,Ulchi.DG
```

**Output:**
```
qpWave: French.DG, Sardinian.DG, Basque.DG
Outgroups: Mbuti.DG, Han.DG, Papuan.DG, Karitiana.DG, Ulchi.DG

Rank tests (* rejected at alpha 0.05):
  Rank   chisq    dof          p
     0  327.8390     8  0.000000 *
     1    5.2071     3  0.157243

Estimated rank: 1 (the lowest rank not rejected)
=> At least 2 streams of ancestry, as seen from these right populations: a
   lower bound, as other right populations or more data can show more streams
   (the rank can be at most 2 here).
```

### `popmix dates`

Estimate admixture timing from LD decay.

```bash
popmix dates \
  -i aadr_v66p1 \
  --admixed French.DG \
  --sources Russia_Samara_EBA_Yamnaya.AG,Germany_HalberstadtSonntagsfeld_EN_LBK.AG \
  --qbin 10
```

**Output:**
```

DATES Results: French.DG = mix of Russia_Samara_EBA_Yamnaya.AG and Germany_HalberstadtSonntagsfeld_EN_LBK.AG
============================================================
Amplitude (fit): 0.003202
Estimated generations: 128.1 ± 21.9
Date: 3716 ± 636 years before the admixed samples lived (29 years/gen, taken as
      exact; give --sample-age for years BP)
Fit R²: 0.3055 (how well one exponential fits; it does not show a single pulse)
One pulse is not rejected: a second exponential is not supported (both
  amplitudes and the dates' difference must clear 2 SE); admixture over a short
  span fits one too
SNPs used: 828743
LD bins: 1000

LD Decay (first 10 bins):
  Dist(cM)  Pairs      Correlation
     0.1    718093027  +0.061655
     0.2    612297992  +0.014745
     0.3    606673741  +0.007456
     0.4    598724003  +0.005038
     0.5    592469549  +0.003147
     0.6    590472674  +0.002617
     0.7    589458801  +0.002356
     0.8    584658575  +0.002560
     0.9    580764843  +0.001814
     1.0    583285720  +0.001617
```

`--qbin 10` bins SNPs on an FFT mesh: much faster on data this size, and
slightly approximate. The default, 0, visits every SNP pair.

DATES counts generations back from when the admixed samples lived. For
ancient samples, give `--sample-age` (years BP, with `--sample-age-se`) and
the generation time's uncertainty as `--generation-time-se`; both enter the
date's SE.

### `popmix convertf`

Convert between genotype file formats.

```bash
# Convert VCF to PLINK (native VCF support!)
popmix convertf -i data.vcf.gz -o data_plink -of plink

# Convert PLINK to EIGENSTRAT
popmix convertf -i data -o data_eigen -of eigenstrat

# Convert with explicit input format
popmix convertf -i data -o data_plink -if eigenstrat -of plink
```

**Input formats:** `vcf`, `ancestrymap`, `eigenstrat`, `packedancestrymap`, `tgeno`, `plink`/`packedped`, `ped`

**Output formats:** `vcf`, `ancestrymap`, `eigenstrat`, `packedancestrymap`, `tgeno`, `plink`/`packedped`, `ped`

Any input format converts to any output format.

## Helpful Error Messages

When a population name is wrong, the error suggests the closest matches:

```bash
popmix f2 -i aadr_v66p1 --pop1 French --pop2 Yoruba.DG
```

**Output** (on stderr, exit code 1):
```
Error: Population 'French' not found in dataset.

Did you mean one of these?
  - French.DG (31 samples)

Tip: List all populations with: popmix populations aadr_v66p1
Tip: Search populations with: popmix populations aadr_v66p1 --filter "Fren*"
```

## Python API

### Basic Usage

```python
import popmix as pm

# Initialize thread pool (default: 4 threads)
pm.init_threads(8)

# Read genotypes (auto-detects format)
geno = pm.read_genotypes("/path/to/data")
print(f"Loaded {geno.n_snps} SNPs x {geno.n_samples} samples")

# Read VCF directly (use full path with extension)
geno = pm.read_vcf("/path/to/data.vcf.gz")
# Or auto-detect
geno = pm.read_genotypes("/path/to/data.vcf.gz")

# Get population list with counts
pop_counts = pm.list_populations("/path/to/data")
for pop, count in pop_counts[:10]:
    print(f"  {pop}: {count} samples")
```

### Population Discovery

```python
# List all populations with sample counts
pop_counts = pm.list_populations("/path/to/data")

# Get suggestions for a typo
suggestions = pm.suggest_populations("/path/to/data", "Frnch")
# Returns: [("French", 31), ("FIN", 89), ...]
```

### Merging Datasets

```python
# Merge two datasets
result = pm.merge(
    file_a="my_samples",
    file_b="/references/aadr/v66.p1/v66.p1_1240K.aadr.patch.PUB",
    output="merged_data",
    output_format="plink"
)
print(f"Merged {result['samples_merged']} samples, {result['snps_merged']} SNPs")
```

### Computing F-statistics

```python
# Method 1: Direct computation (for small datasets)
geno = pm.read_genotypes("/path/to/data")
af = geno.allele_frequencies(populations=["French", "Yoruba", "Han"])
f2 = pm.f2_from_frequencies(af)

# Compute statistics
result = f2.f2("French", "Yoruba")
print(f"f2 = {result['est']:.6f} ± {result['se']:.6f}")  # also z, p, n_snps

# Method 2: extract_f2 (recommended; PACKEDANCESTRYMAP, PLINK .bed,
# EIGENSTRAT and TGENO input is read a chromosome at a time, the other
# formats into memory first)
f2 = pm.extract_f2("/path/to/data", populations=["French", "Yoruba", "Han"])
f2.save("f2_blocks/")  # Save for later use

# Load precomputed F2 blocks
f2 = pm.read_f2("f2_blocks/")
```

### Admixture Analysis

```python
# qpAdm
result = pm.qpadm(
    f2,
    left=["Yamnaya", "Anatolia_N"],  # the sources, as admixtools2's left
    right=["Mbuti", "Han", "Papuan"],
    target="French",
)
print(f"Weights: {dict(zip(result.sources, result.weights))}")
print(f"chisq = {result.chisq:.3f}, dof = {result.dof}, p = {result.p:.3g}")

# qpWave
result = pm.qpwave(
    f2,
    left=["French", "Spanish", "Italian"],
    right=["Mbuti", "Han", "Papuan"]
)
print(f"Estimated rank: {result.estimated_rank}")
```

### DATES (Admixture Dating)

```python
result = pm.dates("/path/to/data", "French", ["Yamnaya", "Anatolia_N"])
print(f"Admixture: {result.generations:.0f} generations ago")
print(f"Years BP: {result.years_bp:.0f} ± {result.years_bp_se:.0f}")
```

### File Format Conversion

```python
# Convert VCF to PLINK (native VCF support!)
pm.convertf(
    input_prefix="/path/to/data.vcf.gz",  # Full path for VCF
    output_prefix="/path/to/plink_data",
    output_format="plink"
)

# Auto-detect input, specify output
pm.convertf(
    input_prefix="/path/to/plink_data",
    output_prefix="/path/to/eigen_data",
    output_format="eigenstrat"
)

# Explicit formats
pm.convertf(
    input_prefix="/path/to/data",
    output_prefix="/path/to/output",
    input_format="plink",
    output_format="packedancestrymap"
)

# Detect format
fmt = pm.detect_format("/path/to/data.vcf.gz")
print(f"Format: {fmt}")  # "VCF"

fmt = pm.detect_format("/path/to/plink_data")
print(f"Format: {fmt}")  # "PACKEDPED"
```

### Errors

Every error popmix raises is a `popmix.PopmixError` and also the built-in
exception plain Python would raise for the same failure, so
`except ValueError` keeps working:

| Exception | Also a | Raised for |
|---|---|---|
| `InputError` | `ValueError` | a bad argument, a malformed file |
| `PopulationNotFoundError` | `ValueError` (an `InputError`) | a population not in the data |
| `MissingFileError` | `FileNotFoundError` | a file that is not there |
| `FileError` | `OSError` | reading or writing a file failed |
| `ComputationError` | `RuntimeError` | valid input, failed computation (a singular system) |
| `InternalError` | `RuntimeError` | a bug in popmix: please report it |

```python
try:
    f2 = pm.extract_f2("data/aadr", ["French", "Frnech"])
except pm.PopulationNotFoundError as e:
    print(e)  # Population not found: 'Frnech'
    print(pm.suggest_populations("data/aadr", "Frnech"))  # [('French', 28), ...]
```

Each popmix warning (VCF records left out, too few jackknife blocks, an f2
extraction that keeps few SNPs, a DATES or ROLLOFF fit that gives no date)
is a `popmix.PopmixWarning`, a `UserWarning`; the command line prints each
as one `Warning: ...` line on stderr. To stop on a warning instead:

```python
import warnings
warnings.simplefilter("error", pm.PopmixWarning)
```

## Output Formats

Commands that report a few statistics (`f2`, `f3`, `f4`, `qpadm`, `qpwave`,
`dates`, `qpgraph`, ...) print text by default and take `--format json` or
`--format tsv`. The scans (`qpdstat`, `qp3pop`, `outgroup-f3`,
`dstat-matrix`, `kinship`, `sfs`) write a TSV table (or JSON with
`--format json`) to stdout, or to a file with `-o`. `pca`, `admixture`
and `rolloff` write their result files under `--output-prefix`.
Each command's `--help` lists what it takes.

Bad input gives a one-line `Error: ...` and exit code 1; `popmix --debug
...` shows the traceback.

## Caveats

- **Simulation is yours; popmix reads it.** To calibrate a design, simulate
  datasets under a known model with [msprime](https://tskit.dev/msprime/)
  (or any simulator) in your own script, write them as VCF or EIGENSTRAT,
  and run `popmix calibrate-qpadm` or `calibrate-f4` on them: the share of
  replicates rejected is the false-positive rate when the model is true and
  the power when it is false. msprime is GPL-3; popmix (MIT) never imports
  it.
- **Not rejected is not proven.** A qpAdm model that is not rejected may
  not be the right one (others can fit too; popmix lists the simpler models
  of popdrop that also fit), and qpWave's rank is a lower bound on the
  streams of ancestry, never proof of a clade.
- **Projected samples shrink toward the origin.** In a PCA, samples
  projected onto the axes sit closer to the centre than samples of the same
  population that built the axes, by half or more on later components. Compare projected
  ancient samples with reference samples projected too (`pca --holdout`).
- **One date is not one pulse.** DATES and ROLLOFF fit one exponential;
  their two-pulse check says when two fit better, but admixture over a
  short span fits one exponential as well.
- **A fit is not always a date.** When ancestry LD rises with distance, or
  the best DATES or ROLLOFF fit is at the edge of the decays searched, the
  curve determines no date; popmix warns that the number it reports is not
  one. It also warns when the fitted decay explains the curve no better than
  a constant (an F test, p above 0.05): the curve is noise, and the decay
  fits a few of its bins. A target that is not admixed from those sources
  gives such curves.
  Both also warn when leaving out a chromosome gives such a curve, since the
  jackknife is built from those fits. DATES also warns when bins of the fit
  have no SNP pair (a curve too sparse to date), and ROLLOFF with
  `chithresh` above 0 needs `minparentcount` (10) samples in each
  reference.
- **Low-coverage samples.** Pseudo-haploid samples count one allele per
  SNP; project them in a PCA rather than build the axes from them, and use
  `kinship --method read` rather than KING-robust. `popmix samples` lists
  each sample's calls. A few such samples may share no SNP at all: f2
  extraction then stops with `maxmiss` 0 (the default), and `maxmiss` 1
  (any SNP with data for a pair) keeps them. Short of that, many sparse
  populations leave few SNPs: f2 blocks of AADR's 497 groups of 10 or more
  samples keep 240 of its 1,150,639 autosomal SNPs, and popmix warns when
  blocks keep less than 10% of the SNPs read. Extract each model's
  populations on their own, or raise `maxmiss`. Ask a PCA for fewer
  components than it has samples (popmix warns of a component with
  eigenvalue 0). ADMIXTURE refuses a sample with no genotype at the SNPs
  used, and on a few sparse samples its likelihood has many local maxima:
  run several seeds and keep the highest log-likelihood.
- **Reference tools' behaviours.** Where popmix corrects a reference
  tool's bug, `--compat` reproduces it; [DEVIATIONS.md](../DEVIATIONS.md)
  lists every difference.

## Performance Tips

1. **Use PACKEDANCESTRYMAP, PLINK .bed, EIGENSTRAT or TGENO input**: popmix
   reads all four in place, a part at a time, and only for the populations
   asked for. It decompresses and parses a VCF on every run and holds it
   whole in memory (packed, 2 bits a genotype: the genome-wide 1000
   Genomes 30x calls, 3,202 samples x 61.6M SNPs, take 59 GB to convert;
   plan for samples x SNPs / 4 bytes), so convert a large VCF once:
   ```bash
   popmix convertf -i data -o data_packed -of packedancestrymap
   popmix extract-f2 -i data_packed -o f2/ --populations Pop1,Pop2,Pop3
   ```

2. **Name only the populations you need**: f2 blocks hold every pair of the
   populations given, so their size grows with the square of their number.

3. **Threads** help every analysis, best at about 4 on a laptop; on a
   machine with few performance cores, 16 threads can be slower than 4:
   ```bash
   popmix --threads 4 pca ...
   ```

4. **Save F2 blocks** to avoid recomputation:
   ```python
   f2.save("f2_blocks/")
   f2 = pm.read_f2("f2_blocks/")  # Instant reload
   ```

## More analyses

The Python API and CLI also cover these analyses, each documented in
`--help` or its docstring:

| Command / function | What |
|--------------------|------|
| `qpdstat`, `qp3pop`, `outgroup-f3`, `dstat-matrix` | f4/D and f3 scans from genotypes or f2 blocks, matrices and heatmaps |
| `qpgraph`, `find-graphs` | admixture graph fits (`--plot`, `--dot`) and searches (stepwise, exhaustive) |
| `pm.qpadm_rotate`, `qpadm_multi`, `qpwave_pairs`, `qpadm_models` | many qpAdm models at once |
| `pm.*_resample_snps`, `*_resample_inds`, `compare_fits` | jackknife and bootstrap resampling, individuals left out |
| `pca` | smartpca PCA with projection and Tracy-Widom tests |
| `kinship` | KING-robust and READ kinship |
| `sfs` | joint and projected site-frequency spectra |
| `admixture` | ADMIXTURE: unsupervised, supervised, projection, cross-validation |
| `rolloff` | admixture dates from weighted LD |
| `pm.read_admixtools2_f2`, `write_admixtools2_f2` | admixtools2 f2 directories |
