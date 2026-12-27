#!/usr/bin/env bash
# Record of the steps run so far (NA12878 exome, chr20, hg19).
# Reads and truth set: Genome in a Bottle. Data are not stored in this repo.
set -euo pipefail

# Reference preparation
bwa index data/chr20.fa
samtools faidx data/chr20.fa
gatk CreateSequenceDictionary -R data/chr20.fa

# Read QC and adapter trimming
fastqc --outdir results/fastqc -t 2 data/NIST7035_L001_R1.fastq.gz data/NIST7035_L001_R2.fastq.gz
fastp -i data/NIST7035_L001_R1.fastq.gz -I data/NIST7035_L001_R2.fastq.gz \
  -o data/trim_R1.fastq.gz -O data/trim_R2.fastq.gz \
  --detect_adapter_for_pe --thread 6 \
  --html results/fastp.html --json results/fastp.json

# Alignment, keeping reads that mapped to chr20
bwa mem -t 6 -R '@RG\tID:NIST7035_L001\tSM:NA12878\tPL:ILLUMINA\tLB:NIST7035' \
  data/chr20.fa data/trim_R1.fastq.gz data/trim_R2.fastq.gz \
  | samtools view -b -F 4 | samtools sort -@ 4 -o results/NA12878.chr20.bam
samtools index results/NA12878.chr20.bam

# Duplicates and target coverage
gatk --java-options "-Xmx4g" MarkDuplicates -I results/NA12878.chr20.bam \
  -O results/NA12878.chr20.dedup.bam -M results/dup_metrics.txt
samtools index results/NA12878.chr20.dedup.bam

# Variant calling inside exome targets
gatk --java-options "-Xmx5g" HaplotypeCaller -R data/chr20.fa \
  -I results/NA12878.chr20.dedup.bam \
  -L data/targets_chr20.bed --interval-padding 100 \
  --minimum-mapping-quality 30 \
  -O results/NA12878.chr20.raw.vcf.gz
