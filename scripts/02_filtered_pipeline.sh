#!/usr/bin/env bash
# Realign only reads that a whole-genome alignment confidently places on chr20.
set -euo pipefail
cd ~/exome-variants
G=https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/NA12878/Garvan_NA12878_HG001_HiSeq_Exome
B=$G/project.NIST_NIST7035_H7AP8ADXX_TAAGGCGA_1_NA12878.bwa.markDuplicates

# 1. names of reads placed on chr20 (primary alignment, MAPQ 20 or more)
samtools view -q 20 -F 0x900 -X $B.bam $B.bai chr20 | cut -f1 | sort -u > results/chr20_readnames.txt
echo "read names: $(wc -l < results/chr20_readnames.txt)"

# 2. extract those reads from the trimmed FASTQ
for r in R1 R2; do
  seqtk subseq data/trim_$r.fastq.gz results/chr20_readnames.txt | gzip > data/chr20_$r.fastq.gz
done
n=$(zcat data/chr20_R1.fastq.gz | awk 'END{print NR/4}')
echo "R1 reads extracted: $n"
if [ "$n" -lt 100000 ]; then echo "Too few reads: read names probably do not match"; exit 1; fi

# 3. align to chr20, mark duplicates
bwa mem -t 6 -R '@RG\tID:NIST7035_L001\tSM:NA12878\tPL:ILLUMINA\tLB:NIST7035' \
  data/chr20.fa data/chr20_R1.fastq.gz data/chr20_R2.fastq.gz \
  | samtools sort -@ 4 -o results/v2.chr20.bam -
samtools index results/v2.chr20.bam
samtools flagstat results/v2.chr20.bam > results/flagstat_v2.txt
gatk --java-options "-Xmx4g" MarkDuplicates -I results/v2.chr20.bam \
  -O results/v2.dedup.bam -M results/dup_metrics_v2.txt
samtools index results/v2.dedup.bam

# 4. call variants inside the exome targets
gatk --java-options "-Xmx4g" HaplotypeCaller -R data/chr20.fa -I results/v2.dedup.bam \
  -L data/targets_chr20.bed --interval-padding 100 --minimum-mapping-quality 30 \
  -O results/v2.raw.vcf.gz

# 5. benchmark against the GIAB truth set
rtg vcfeval -b data/truth_chr20.vcf.gz -c results/v2.raw.vcf.gz \
  -t data/chr20.sdf -e data/eval_regions.bed --sample HG001,NA12878 -o results/vcfeval_v2
cat results/vcfeval_v2/summary.txt
echo DONE
