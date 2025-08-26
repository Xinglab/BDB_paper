# Preprocess genome sequencing data

This analysis preprocesses genome sequencing data (in our case, whole genome sequencing data) in prepare it for downstream analyses. This analysis is required for all downstream analysis.

## Dependencies

**Tools:**

* [bcftools](https://samtools.github.io/bcftools/)

## Prerequisites:

We assume that you already have a single VCF file containing genetic variant information from all members of your cohort. We also assume that the VCF file is analysis ready (including performing QC and filtering).

## Steps:

**1. Split multiallelics and left align and normalize variants**

To ensure consistency with our pipelines, multiallelic splitting and left alignment and normalization of variants needs to be performed. You can do this by running the following bcftools command

```bcftools norm --threads 4 -m -any --multi-overlaps . --fasta-ref *HUMAN GENOME REFERENCE FASTA FILE* -c e -o *OUTPUT VCF FILE* *INPUT VCF FILE*```