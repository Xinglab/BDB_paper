# Getting gnomAD allele frequency information on cohort variants (needed for allele-specific and genetic disease diagnosis analyses)

This analysis retrieves the gnomAD allele frequency (AF) of each variant in the genome sequencing data. This will be used in the allele-specific and genetic disease diagnosis analyses.

## Prerequisites

* You should have run the [Preprocess genome sequencing data](https://github.com/Xinglab/BDB_paper/blob/main/preprocess_genome_sequencing) analysis and have a VCF file containing all variants in your cohort that is analysis ready

## Dependencies

**Tools:**

* [ANNOVAR](https://annovar.openbioinformatics.org/en/latest/)
* Python
    * [cyvcf2](https://brentp.github.io/cyvcf2/)
    * [pandas](https://pandas.pydata.org/)

## Scripts (included in this folder)

* [find_common_variants_rna_dna.py](https://github.com/Xinglab/BDB_paper/blob/main/dna_rna_check/find_common_variants_rna_dna.py)
* [check_rna_dna_match.py](https://github.com/Xinglab/BDB_paper/blob/main/dna_rna_check/check_rna_dna_match.py)

## Steps:

**1. Run ANNOVAR to get **

Use [longcallR](https://github.com/huangnengCSU/longcallR) to call variants on the lrRNA-seq data. Please see the user manual of longcallR for detailed instructions.

**2. Find overlap between DNA and RNA variants**

Run ```find_common_variants_rna_dna.py``` to find shared variants between one lrRNA-seq based VCF file and each DNA-based VCF file. You should run this command for all lrRNA-seq VCF files seperately.

Here is the usage of this python script:

```
usage: find_common_variants_rna_dna.py [-h] -i /path/to/input/longcallr/vcf
                                       -s Name of sample for which the long read RNA seq was performed
                                       -d /path/to/WGS/vcf/directory

Runs bcftools isec on vcf file from longcallr and a panel of vcf files of WGS data. Produces vcf output files in the
format of {rna_sample}_{wgs_sample}.vcf, which contain the number of shared variants between the longcallr vcf for
sample {rna_sample} and the WGS vcf for sample {wgs_sample}. Assuming that your cohort has n samples, this script will
output n files in your current working directory, each named [rna_sample]_[wgs_sample].vcf, which contains the
variants that were called in the RNA variant calls of [rna_sample] and the DNA variant calls of [dna_sample]

options:
  -h, --help            show this help message and exit
  -i /path/to/input/longcallr/vcf
                        Path to VCF file of long read RNA seq data produced by longcallr. Must be bgzipped and tabix
                        indexed
  -s Name of sample for which the long read RNA seq was performed
                        Name of sample for which the long read RNA seq was performed.
  -d /path/to/WGS/vcf/directory
                        Path to directory containing WGS VCF files of samples in your population. Please ensure that
                        this directory contains only vcfs you want to include in the analysis and nothing else. Please
                        also ensure each vcf in this directory is in the format of {SAMPLE_NAME}.vcf or
                        {SAMPLE_NAME}.vcf.gz. Note that {SAMPLE_NAME} cannot contain a "."
```

**3. Find matching pairs of RNA and DNA samples**

Run ```check_rna_dna_match.py``` on the results from step 2 to find, for each RNA sample, the best matching DNA sample (the one with the most overlapping variants). You can then check for any mismatches.

```
usage: check_rna_dna_match.py [-h] -d /path/to/directory/with/find_common_variants_rna_dna.py/output/files

Finds the best match WGS sample for a long read RNA seq sample using the output of find_common_variants_rna_dna.py. Prints the best matching DNA sample for each RNA sample.

options:
  -h, --help            show this help message and exit
  -d /path/to/directory/with/find_common_variants_rna_dna.py/output/files
                        Directory containing all outputs of find_common_variants_rna_dna.py
```
