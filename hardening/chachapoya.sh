#!/usr/bin/env bash
# The user's chachapoya reads (SRR1298755) to a pseudohaploid sample on the
# AADR 1240K panel (TASKS.md Q4): fastp merges the pairs, bwa aln aligns them
# to hs37d5 with the usual ancient-DNA settings, samtools drops duplicates
# and reads under MAPQ 25, pileupCaller samples one read per 1240K site.
# Writes ~/data/chachapoya/chachapoya.{geno,snp,ind} (EIGENSTRAT).
set -euxo pipefail
D=$HOME/data/chachapoya; R=$HOME/data/hs37d5/hs37d5.fa.gz; T=$HOME/tools/bin
SNP=$HOME/data/aadr_v66p1/v66.p1_1240K.aadr.patch.PUB.snp
sudo apt-get install -y -q fastp >/dev/null
[ -x $T/pileupCaller ] || { curl -fsSL -o $T/pileupCaller https://github.com/stschiff/sequenceTools/releases/download/v1.6.0.0/pileupCaller-Linux-X64; chmod +x $T/pileupCaller; }
cd $D
fastp -i SRR1298755_1.fastq.gz -I SRR1298755_2.fastq.gz --merge --merged_out merged.fq.gz \
  -o unmerged_1.fq.gz -O unmerged_2.fq.gz --length_required 30 --thread 16 -j fastp.json -h fastp.html
bwa aln -t 16 -l 1024 -n 0.01 -o 2 $R merged.fq.gz > merged.sai
bwa samse -r '@RG\tID:SRR1298755\tSM:chachapoya' $R merged.sai merged.fq.gz \
  | samtools view -b -q 25 -F 4 - | samtools sort -@ 8 -o sorted.bam -
samtools markdup -r -@ 8 sorted.bam dedup.bam && samtools index dedup.bam
samtools flagstat dedup.bam > flagstat.txt
awk '{print $2"\t"$4}' $SNP > sites.txt
samtools mpileup -B -q 25 -Q 30 -l sites.txt -f $R dedup.bam \
  | $T/pileupCaller --randomHaploid --sampleNames chachapoya --samplePopName Chachapoya \
      -f $SNP -e chachapoya
echo CHACHAPOYA-DONE
