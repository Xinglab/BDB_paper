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

* [make_gnomad_annotations.py](https://github.com/Xinglab/BDB_paper/blob/main/get_gnomad_af/make_gnomad_annotations.py)

## Steps:

**1. Run ANNOVAR to get gnomAD WES and WGS variant allele frequencies**

Install [ANNOVAR](https://annovar.openbioinformatics.org/en/latest/) and download the latest gnomAD exome and genome allele frequency databases. Note that we use the gnomad40_exome and gnomad40_genome databases in our paper. We also use the refGene and ensGene databases as well. Run ANNOVAR on the VCF file output from the [Preprocess genome sequencing data](https://github.com/Xinglab/BDB_paper/blob/main/preprocess_genome_sequencing) analysis, which contains all variants for all individuals of the cohort. The exact command we used to annotate our BDB VCF was:

```perl table_annovar.pl --buildver hg38 --remove --outfile gnomad4 -protocol refGene,ensGene,gnomad40_exome,gnomad40_genome -operation g,g,f,f -nastring . -polish --vcfinput ***INPUT VCF FILE*** ***ANNOVAR DATABASE DIRECTORY***```

You command may look a bit different than ours, so please refer to the ANNOVAR documentation for more details on how to do this tool.

**2. Extract gnomAD WES and WGS variant allele frequencies from ANNOVAR output**

Run ```make_gnomad_annotations.py``` to parse the ANNOVAR output VCF and create a tsv file mapping each variant to its gnomAD exome and genome allele frequency. This will be used in downstream analyses.

```
usage: make_gnomad_annotations.py [-h] -i /path/to/input/vcf -o /path/to/output/file

Generates a tsv file mapping variants to their gnomad AF values from an annovar annotated vcf with gnomad
AF values

options:
  -h, --help            show this help message and exit
  -i /path/to/input/vcf
                        Path to vcf output by annovar
  -o /path/to/output/file
                        Path to the output tsv file
```
