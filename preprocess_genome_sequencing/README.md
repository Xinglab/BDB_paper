# Preprocess genome sequencing data

This analysis preprocesses genome sequencing data (in our case, whole genome sequencing data) to prepare it for downstream analyses. This analysis is required for all downstream analysis.

## Prerequisites:

We assume that you already have a single VCF file containing genetic variant information from all members of your cohort. We also assume that the VCF file is analysis ready (including performing QC and filtering). 

NOTE: for the Mendelian disease diagnosis pipeline, we also use genetic variant data from the parents of each cohort member. Therefore, to prepare data for that analysis specifically, start with a VCF file containing variant calls from all cohort members and their parents (if available). 

## Dependencies

**Tools:**

* [bcftools](https://samtools.github.io/bcftools/)

## Steps:

**1. Split multiallelics and left align and normalize variants**

To ensure consistency with our pipelines, multiallelic splitting and left alignment and normalization of variants need to be performed. If you already did this, feel free to skip this analysis. You can do this by running the following bcftools command:

```bcftools norm --threads 4 -m -any --multi-overlaps . --fasta-ref *HUMAN GENOME REFERENCE FASTA FILE* -c e -o *OUTPUT VCF FILE* *INPUT VCF FILE*```