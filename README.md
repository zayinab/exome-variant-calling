# Exome variant calling and benchmarking: NA12878, chr20 (hg19)

## Question
How accurately can a standard pipeline (fastp, BWA-MEM, GATK) call germline variants
from a public exome, when scored against the Genome in a Bottle truth set?

## Data
- NA12878 (HG001) exome, Garvan HiSeq, library NIST7035 lane 1 (GIAB)
- Reference: hg19 chr20. Targets: Nextera Rapid Capture Expanded Exome
- Truth set: GIAB v4.2.1 (GRCh37), evaluated only where targets and high-confidence regions overlap (1,519,498 bases)

## Pipeline
fastp (adapter trimming), BWA-MEM, GATK MarkDuplicates, GATK HaplotypeCaller (targets +/- 100 bp, mapping quality 30 or more), rtg vcfeval

## Results
| Analysis | Precision | Sensitivity | F-measure | False positives |
|---|---|---|---|---|
| Reads aligned to chr20 only | 0.166 | 0.878 | 0.279 | 5,637 |
| Reads pre-filtered to chr20 | **0.966** | 0.885 | **0.924** | 40 |

Target coverage after duplicate marking in the first alignment: mean 37.6x, 82.5% of bases at 10x or more, 63.2% at 20x or more.

## What went wrong first, and the fix
Aligning all exome reads to a chr20-only reference forced reads from other chromosomes
(paralogs, pseudogenes) onto chr20. The false positives showed this: about twice the depth
of true variants (76 vs 35) and 97% heterozygous. About 13% of reads mapped to chr20, against
roughly 2.5% expected. I kept only reads that GIAB's whole-genome alignment places on chr20
(MAPQ 20 or more), realigned them, and precision rose from 16.6% to 96.6%.

## Limitations
- One lane and one chromosome; results may not hold genome-wide
- Read selection used GIAB's whole-genome alignment of the same reads, so it is a shortcut, not an independent step
- No base quality recalibration or variant quality score recalibration
- Evaluated in high-confidence regions only; harder regions would score lower

## Annotation and prioritisation
Variants were annotated with SnpEff (GRCh37.75). Of 2,302 annotated calls on chr20 targets,
17 were predicted HIGH impact. Restricting to the high-confidence benchmark regions
(1,170 variants) left 8 (see `results/high_impact_variants.tsv`).

Most of the 9 that dropped out were in paralogous or repetitive regions, including cancelling
frameshift pairs in SIRPA/SIRPB1 and a frameshift in FRG1B, which are likely alignment
artifacts, not real loss-of-function variants.

NA12878 is a healthy individual, so these are not disease findings. Everyone carries some
loss-of-function variants. No population-frequency filter was applied, so common benign variants
are still on the list.

### Checking the shortlist against the truth set
Of the 8 HIGH-impact variants in the confident regions, 7 matched GIAB truth calls and 1
(an HRH3 deletion in what is probably a GC-rich region) was a false positive. This confirms the
variants are real, not that they are damaging; healthy people carry loss-of-function variants.
The sample is small, so 7 of 8 is a rough indication, not a measured precision.
