# Allele-specific splice junction analysis

This analysis uses allele-specific splice junction analysis to discover, for each sample in the cohort, splice junctions that are differentially used between the two haplotypes of that sample. It also finds all proximal heterozygous variants near a differentially used splice junction that could explain the observed allele-specific usage of the splice junction. Additional downstream analysis include: comparison of allele specific splice junction associated variants to sjQTLs, SpliceAI prioritization of likely causal splicing mutations responsible for allele-specific splice junctions, analysis of SpliceAI prioritized variants across genes and the cohort, implication of SpliceAI prioritized variants in GWAS loci, and the *CARD9* and *PUF60* analyses shown in the paper. 

Because this section comprises many different analyses, each one will have its own dedicated folder with associated documentation and code.

## Table of contents for major analyses

### 1. [Finding allele-specific splice junctions and their associated variants](https://github.com/Xinglab/BDB_paper/blob/main/allele_specific_analysis/find_allele_specific_sjs_and_variants)
### 2. [sjQTL comparison analysis](https://github.com/Xinglab/BDB_paper/blob/main/allele_specific_analysis/sjqtl_comparison)
### 3. [Haplotype informative SNP distance analysis](https://github.com/Xinglab/BDB_paper/blob/main/allele_specific_analysis/find_haplotype_informative_snp_distances)
### 4. [SpliceAI variant prioritization and analysis](https://github.com/Xinglab/BDB_paper/blob/main/allele_specific_analysis/spliceai_analysis)
### 5. [Explaining GWAS loci with SpliceAI prioritized variants](https://github.com/Xinglab/BDB_paper/blob/main/allele_specific_analysis/explain_gwas)
### 6. [Allele-specific *CARD9* and *PUF60* splicing event analyses](https://github.com/Xinglab/BDB_paper/blob/main/allele_specific_analysis/CARD9_PUF60_analyses)