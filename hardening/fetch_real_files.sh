#!/usr/bin/env bash
# Fetch the public files hardening/real_files.py runs on, into ~/data/real
# (the VM; locally they are under /references and /8tb/1000genomes):
# 1000 Genomes phase 3 chr22 and chr10 (VCF and BCF) and its sample panel,
# the 1000 Genomes 30x high-coverage chr22 (GRCh38), the GIAB HG002 v4.2.1
# benchmark VCF (GRCh38), DeepVariant 1.9's HG002 WGS gVCF and VCF, and
# gnomAD v3.1.2 chrY sites. Then chr10 as PLINK
# 1 (plink2 --make-bed) and a bgzipped copy of chr22 renamed .vcf.bgz.
set -euo pipefail
D=$HOME/data/real; mkdir -p $D; cd $D
G1K=https://ftp.1000genomes.ebi.ac.uk/vol1/ftp
P3=ALL.%s.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes
get() { [ -s "$2" ] && return; curl -fsSL --retry 5 -o "$2.part" "$1" && mv "$2.part" "$2"; }
get $G1K/release/20130502/$(printf $P3 chr22).vcf.gz $(printf $P3 chr22).vcf.gz &
get $G1K/release/20130502/$(printf $P3 chr10).vcf.gz $(printf $P3 chr10).vcf.gz &
BCF10=ALL.chr10.phase3_shapeit2_mvncall_integrated_v5.20130502.genotypes.bcf  # v5, not v5b
get $G1K/release/20130502/supporting/bcf_files/$BCF10 $BCF10 &
get $G1K/release/20130502/integrated_call_samples_v3.20130502.ALL.panel integrated_call_samples_v3.20130502.ALL.panel &
get $G1K/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/1kGP_high_coverage_Illumina.chr22.filtered.SNV_INDEL_SV_phased_panel.vcf.gz \
    1kGP_high_coverage_Illumina.chr22.filtered.SNV_INDEL_SV_phased_panel.vcf.gz &
get https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/NISTv4.2.1/GRCh38/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz \
    HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz &
DV=gs://deepvariant/case-study-outputs/1.9.0/deeptrio/WGS
test -s HG002.output.g.vcf.gz || gsutil -q cp $DV/HG002.output.g.vcf.gz $DV/HG002.output.vcf.gz . &
test -s gnomad.genomes.v3.1.2.sites.chrY.vcf.bgz || \
    gsutil -q cp gs://gcp-public-data--gnomad/release/3.1.2/vcf/genomes/gnomad.genomes.v3.1.2.sites.chrY.vcf.bgz . &
wait
for f in $(printf $P3 chr22).vcf.gz $(printf $P3 chr10).vcf.gz $BCF10 \
         1kGP_high_coverage_Illumina.chr22.filtered.SNV_INDEL_SV_phased_panel.vcf.gz \
         HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz gnomad.genomes.v3.1.2.sites.chrY.vcf.bgz \
         HG002.output.g.vcf.gz HG002.output.vcf.gz; do
  test -s "$f" || { echo "missing: $f"; exit 1; }
done
test -s $(printf $P3 chr10).bed || \
    plink2 --vcf $(printf $P3 chr10).vcf.gz --snps-only just-acgt --max-alleles 2 --set-missing-var-ids @:# \
           --make-bed --out $(printf $P3 chr10) --threads 4 > /dev/null
test -s chr22_renamed.vcf.bgz || cp $(printf $P3 chr22).vcf.gz chr22_renamed.vcf.bgz
echo FETCH-DONE
