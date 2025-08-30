# GWAS colocalization

This analysis colocalizes sjQTL loci with GWAS loci to find splicing explanations behind GWAS loci.

## Prerequisites

* You should have run the [sjQTL mapping](https://github.com/Xinglab/BDB_paper/blob/main/common_splicing_variant_analysis/sjqtl_mapping) analysis and have sjQTL results from that analysis

## Dependencies

**Tools:**

* Python
  * [pandas](https://pandas.pydata.org/)
  * [tqdm](https://github.com/tqdm/tqdm)
  * [pysam](https://pysam.readthedocs.io/en/latest/api.html)
  * [pyyaml](https://pyyaml.org/)
* R
  * [coloc](https://github.com/chr1swallace/coloc)
  * [readr](https://cran.r-project.org/web/packages/readr/readme/README.html)

## Scripts (included in this folder)

* [coloc_prep_1.gwas_catalog.py](https://github.com/Xinglab/BDB_paper/blob/main/common_splicing_variant_analysis/gwas_coloc/coloc_prep_1.gwas_catalog.py)
* [coloc_prep_1.finngen.py](https://github.com/Xinglab/BDB_paper/blob/main/common_splicing_variant_analysis/gwas_coloc/coloc_prep_1.finngen.py)
* [coloc_prep_2.gwas_catalog.py](https://github.com/Xinglab/BDB_paper/blob/main/common_splicing_variant_analysis/gwas_coloc/coloc_prep_2.gwas_catalog.py)
* [coloc_prep_2.finngen.py](https://github.com/Xinglab/BDB_paper/blob/main/common_splicing_variant_analysis/gwas_coloc/coloc_prep_2.finngen.py)
* [coloc.gwas_catalog.R](https://github.com/Xinglab/BDB_paper/blob/main/common_splicing_variant_analysis/gwas_coloc/coloc.gwas_catalog.R)
* [coloc.finngen.R](https://github.com/Xinglab/BDB_paper/blob/main/common_splicing_variant_analysis/gwas_coloc/coloc.finngen.R)

## Databases

* [FinnGen](https://www.finngen.fi/en/access_results)
  * [Summary statistics files](https://console.cloud.google.com/storage/browser/finngen-public-data-r12/summary_stats/release?inv=1&invt=Ab5Sdg&pageState=(%22StorageObjectListTable%22:(%22f%22:%22%255B%255D%22)))
    * Download all files
    * Note that these files are for the R12 (Nov 2024) release used in the paper. You may want to find updated summary statistics files for later releases as they come out.
  * [SuSiE fine-mapped results](https://console.cloud.google.com/storage/browser/finngen-public-data-r12/finemap/full/susie?pageState=(%22StorageObjectListTable%22:(%22f%22:%22%255B%255D%22))&inv=1&invt=Ab5SdQ)
    * There are two types of files, those representing results using the default SuSiE coverage (0.95) and those using a more strict SuSiE coverage (0.99). We use the 0.95 cutoff, but feel free to use any of the runs you want. You may have to adjust the code slightly if you are using the more strict SuSiE coverage (0.99) files as they are named differently.
    * Note that these files are for the R12 (Nov 2024) release used in the paper. You may want to find updated summary statistics files for later releases as they come out.

* [GWAS Catalog](https://www.ebi.ac.uk/gwas/home)
  * [All significant GWAS associations](https://www.ebi.ac.uk/gwas/api/search/downloads/alternative)
  * [Trait mappings metadata file](https://www.ebi.ac.uk/gwas/api/search/downloads/trait_mappings)
  * [List of all GWAS studies with summary statistics data](https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/harmonised_list.txt)
    * Download any/all of the data studies you are interested in from this list using something like ```wget```. The filepaths in the linked file are not absolute filepaths, so you must add the prefix ```https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/``` to all filepaths in the linked file. Summary statistics data files all end in ```*.h.tsv.gz```.
    * In addition to the ```*.h.tsv.gz``` files, please make sure to also download metadata files associated with each study of interest. These should be in the same directory as the summary statistics files and have the same prefix but end in ```.h.tsv.gz-meta.yaml``` instead of ```*.h.tsv.gz```.

Note: for some downloads, you will be downloading lots of files. Make sure that you download these files into a single directory with NOTHING else inside that directory. Downstream scripts will assume that the directory containing these database files contain just those files and nothing else.

## Steps:

NOTE: the steps for GWAS Catalog and FinnGen colocalization analysis are the same, but they have different data formats so there are seperate scripts to perform each of the steps on the GWAS Catalog and FinnGen data. 

**1. Get list of all GWAS phenotypes and their significant GWAS loci**

We first begin by processing the GWAS data to identify phenotypes and their top GWAS loci variants. This will be used for the colocalization analysis.

To process the GWAS Catalog data, run ```coloc_prep_1.gwas_catalog.py```. Note that data downloaded from the GWAS Catalog should be input as parameters to the ```--sumstats_dir```, ```--sumstats_metadata_dir```, ```--gwas_trait_mappings_file```, and ```--gwas_catalog_associations_file``` options. See the usage to identify what GWAS Catalog data should be input to what specific parameter. This script will output four files that will be used in downstream analysis. See usage for more details about these output files.

Here is the usage of this python script:

```
usage: coloc_prep_1.gwas_catalog.py [-h] --sumstats_dir /path/to/input/directory/containing/all/sumstats/tsv/files
                                    --sumstats_metadata_dir /path/to/input/directory/containing/all/sumstats/metadata/yaml/files
                                    --gwas_trait_mappings_file /path/to/gwas/catalog/trait/mappings/file
                                    --gwas_catalog_associations_file /path/to/gwas/catalog/associations/file
                                    --efo_id_to_term_file /path/to/EFO/ID/to/disease/output/file
                                    --study_to_efo_to_variants_file /path/to/study/to/efo/to/variants/output/file
                                    --sumstats_id_to_gwas_id_file /path/to/sumstats/id/to/gwas/id/output/file
                                    --efo_to_study_id_file /path/to/efo/to/gwas/study/output/file

Generates files that will be used in the sjQTL GWAS colocalization pipeline

options:
  -h, --help            show this help message and exit
  --sumstats_dir /path/to/input/directory/containing/all/sumstats/tsv/files
                        Path to the directory containing GWAS Catalog summary statistics files, in tsv format
  --sumstats_metadata_dir /path/to/input/directory/containing/all/sumstats/metadata/yaml/files
                        Path to the directory containing GWAS Catalog summary statistics metadata files, in yaml format
  --gwas_trait_mappings_file /path/to/gwas/catalog/trait/mappings/file
                        Path to the GWAS catalog file containing trait information metadata
  --gwas_catalog_associations_file /path/to/gwas/catalog/associations/file
                        Path to the GWAS catalog file containing the variant-disease associations for each GWAS catalog
                        study
  --efo_id_to_term_file /path/to/EFO/ID/to/disease/output/file
                        Path to the file to write the EFO ID to disease term mappings to
  --study_to_efo_to_variants_file /path/to/study/to/efo/to/variants/output/file
                        Path to the file to write the mapping between GWAS Catalog studies and their significant
                        variants and corresponding EFO IDs
  --sumstats_id_to_gwas_id_file /path/to/sumstats/id/to/gwas/id/output/file
                        Path to the file to write the mapping between sumstats IDs and GWAS study IDs
  --efo_to_study_id_file /path/to/efo/to/gwas/study/output/file
                        Path to the file to write the mapping between EFO IDs and GWAS Catalog study IDs
``` 

To process the FinnGen GWAS data, run ```coloc_prep_1.finngen.py```. Note that the directory containing data downloaded from FinnGen should be input to the ```--finngen_susie_dir``` option. This script will output one file that will be used in downstream analysis. See usage for more details about this output file.

Here is the usage of this python script:

```
usage: coloc_prep_1.finngen.py [-h] --finngen_susie_dir /path/to/input/directory/containing/all/FinnGen/SUSIE/results
                               --phenotype_to_variants /path/to/phenotype/to/variants/output/file

Generates files that will be used in the FinnGen sjQTL GWAS colocalization pipeline

options:
  -h, --help            show this help message and exit
  --finngen_susie_dir /path/to/input/directory/containing/all/FinnGen/SUSIE/results
                        Path to the directory containing FinnGen SUSIE fine-mapping results for each GWAS in FinnGen
  --phenotype_to_variants /path/to/phenotype/to/variants/output/file
                        Path to the file to write the mappings between phenotype to top variants for use in the next step
```

**2. Generate input files for colocalization analysis**

Using the results from the previous step, we now generate the input files for the colocalzation analysis. To do this for GWAS Catalog data, run ```coloc_prep_2.gwas_catalog.py```. Note that you will have to input full sjQTL summary statistics generated by ```collate_QTL_results.py``` in the [sjQTL mapping](https://github.com/Xinglab/BDB_paper/blob/main/common_splicing_variant_analysis/sjqtl_mapping) analysis. You will also have to input the human reference genome fasta file and directory containing GWAS Catalog summary statistics. 

This script will output many colocalization files in the format ```*SOME NUMBER*.tsv``` representing the input to one colocalization analysis between a single sjQTL locus and GWAS locus. The ```*SOME NUMBER*``` prefix is an internal colocalization ID number for the colocalization that our code uses. ```coloc_prep_2.gwas_catalog.py``` will also output a file named ```metadata.tsv``` with metadata for each internal colocalization ID number, including the specific sjQTL locus, GWAS locus, and other colocalization information for the internal colocalization ID number.

Here is the usage of this python script:

```
usage: coloc_prep_2.gwas_catalog.py [-h] --sumstats_dir /path/to/input/directory/containing/all/sumstats/tsv/files --genome_fasta /path/to/input/reference/genome/fasta/file --sjQTL_sumstats_file /path/to/full/sjQTL/summary/statistics/file
                                    --efo_id_to_term_file /path/to/EFO/ID/to/disease/input/file --study_to_efo_to_variants_file /path/to/study/to/efo/to/variants/input/file
                                    --sumstats_id_to_gwas_id_file /path/to/sumstats/id/to/gwas/id/input/file --efo_to_study_id_file /path/to/efo/to/gwas/study/input/file [-sjQTL_FDR sjQTL FDR threshold]
                                    [-effect_size_threshold Effect size threshold] [-window_size Window size] [-min_variant_count Variant count threshold] -o /path/to/output/dir

Generates files that will be used to run coloc

options:
  -h, --help            show this help message and exit
  --sumstats_dir /path/to/input/directory/containing/all/sumstats/tsv/files
                        Path to the directory containing GWAS Catalog summary statistics files, in tsv format
  --genome_fasta /path/to/input/reference/genome/fasta/file
                        Path to the fasta file of the reference genome you are using
  --sjQTL_sumstats_file /path/to/full/sjQTL/summary/statistics/file
                        Path to full sjQTL summary statistics file generated by collate_QTL_results.py
  --efo_id_to_term_file /path/to/EFO/ID/to/disease/input/file
                        Path to the file with EFO ID to disease term mappings generated by coloc_prep_1.gwas_catalog.py
  --study_to_efo_to_variants_file /path/to/study/to/efo/to/variants/input/file
                        Path to the file with the mapping between GWAS Catalog studies and their significant variants and corresponding EFO IDs generated by coloc_prep_1.gwas_catalog.py
  --sumstats_id_to_gwas_id_file /path/to/sumstats/id/to/gwas/id/input/file
                        Path to the file with the mapping between sumstats IDs and GWAS study IDs generated by coloc_prep_1.gwas_catalog.py
  --efo_to_study_id_file /path/to/efo/to/gwas/study/input/file
                        Path to the file with the mapping between EFO IDs and GWAS Catalog study IDs generated by coloc_prep_1.gwas_catalog.py
  -sjQTL_FDR sjQTL FDR threshold
                        FDR threshold for the sjQTL analysis to consider an association significant (default: 0.05)
  -effect_size_threshold Effect size threshold
                        Minimum absolute effect size of a variant in the sjQTL analysis to consider association significant (default: 0.05)
  -window_size Window size
                        Window (in base pairs) around the GWAS hit to use for colocalization. Specifically, we will include all GWAS + sjQTL variants that are within this distance of the top GWAS variant in the colocalization analysis
                        (default: 500000)
  -min_variant_count Variant count threshold
                        Minimum number of shared variants at a sjQTL/GWAS loci to run colocalization analysis for (default: 100)
  -o /path/to/output/dir
                        Path to directory to write output files to
```

Run ```coloc_prep_2.finngen.py``` to perform this step for FinnGen data. Note that this script requires a file (specified by the --phenotypes parameter) containing a list of all phenotypes to be analyzed. This is so that you can split up this computation into multiple chunks for parallel processing if you have to hardware. This file should contain one FinnGen phenotype per line. This file can contain as little as one phenotype to as many as all the phenotypes output by ```coloc_prep_1.finngen.py```. Note that you will have to input full sjQTL summary statistics generated by ```collate_QTL_results.py``` in the [sjQTL mapping](https://github.com/Xinglab/BDB_paper/blob/main/common_splicing_variant_analysis/sjqtl_mapping) analysis. You will also have to input the directory containing FinnGen summary statistics. 

The outputs of this script are similiar in format to the outputs of ```coloc_prep_2.gwas_catalog.py```. Therefore, please refer to the description above to see what the output files are for ```coloc_prep_2.finngen.py```

Here is the usage of this python script:

```
usage: coloc_prep_2.finngen.py [-h] --sumstats_dir /path/to/input/directory/containing/all/sumstats/tsv/files --sjQTL_sumstats_file /path/to/full/sjQTL/summary/statistics/file --phenotype_to_variants /path/to/phenotype/to/variants/input/file
                               --phenotypes /path/to/phenotype/list/file [-sjQTL_FDR sjQTL FDR threshold] [-effect_size_threshold Effect size threshold] [-window_size Window size] [-min_variant_count Variant count threshold]
                               -o /path/to/output/dir

Generates files that will be used to run coloc

options:
  -h, --help            show this help message and exit
  --sumstats_dir /path/to/input/directory/containing/all/sumstats/tsv/files
                        Path to the directory containing FinnGen summary statistics files, in tsv format
  --sjQTL_sumstats_file /path/to/full/sjQTL/summary/statistics/file
                        Path to full sjQTL summary statistics file generated by collate_QTL_results.py
  --phenotype_to_variants /path/to/phenotype/to/variants/input/file
                        Path to the file to write the mappings between phenotype to top variants generated by coloc_prep_1.finngen.py
  --phenotypes /path/to/phenotype/list/file
                        Path to the file with list of FinnGen phenotypes to process
  -sjQTL_FDR sjQTL FDR threshold
                        FDR threshold for the sjQTL analysis to consider an association significant (default: 0.05)
  -effect_size_threshold Effect size threshold
                        Minimum absolute effect size of a variant in the sjQTL analysis to consider association significant (default: 0.05)
  -window_size Window size
                        Window (in base pairs) around the GWAS hit to use for colocalization. Specifically, we will include all GWAS + sjQTL variants that are within this distance of the top GWAS variant in the colocalization analysis
                        (default: 500000)
  -min_variant_count Variant count threshold
                        Minimum number of shared variants at a sjQTL/GWAS loci to run colocalization analysis for (default: 100)
  -o /path/to/output/dir
                        Path to directory to write output files to
```

**3. Run colocalization analyses**

Now we are ready to run colocalization analysis. To do this for GWAS Catalog data, run ```coloc.gwas_catalog.R```. Note that the input file to this R script is the ```metadata.tsv``` file that is output by ```coloc_prep_2.gwas_catalog.py```. The output of this script is detailed in the script usage text.

Here is the usage of this R script:

```
Usage: Rscript coloc.gwas_catalog.R <input_file.tsv> <output_directory> <coloc_threshold>
  
  Parameters:
  -----------
  <input_file.tsv>   : Input file containing the colocs to run, generated by coloc_prep_2.gwas_catalog.py
                       
  <output_directory> : Directory where output files will be saved. The script will output:
                       1. A summary TSV file named 'output_pvals_file.tsv' in this directory containing:
                          - coloc_id: ID of the colocalization analysis
                          - coloc_h4_pp: posterior probability of H4 (shared causal variant)
                       2. For each colocalization with H4 >= coloc_threshold:
                          A separate TSV file of likely causal SNPs with format '[coloc_id].causal_snps.tsv'
                       
  <coloc_threshold>  : Threshold for the H4 posterior probability to consider to the coloc significant (between 0 and 1)
```

To perform the colocalization analysis for FinnGen, run ```coloc.finngen.R```. Note that the input file to this R script is the ```metadata.tsv``` file that is output by ```coloc_prep_2.finngen.py```. The output of this script is detailed in the script usage text.

Here is the usage of this R script:

```
Usage: Rscript coloc.finngen.R <input_file.tsv> <output_directory> <coloc_threshold>
  
  Parameters:
  -----------
  <input_file.tsv>   : Input file containing the colocs to run, generated by coloc_prep_2.finngen.py
                       
  <output_directory> : Directory where output files will be saved. The script will output:
                       1. A summary TSV file named 'output_pvals_file.tsv' in this directory containing:
                          - coloc_id: ID of the colocalization analysis
                          - coloc_h4_pp: posterior probability of H4 (shared causal variant)
                       2. For each colocalization with H4 >= coloc_threshold:
                          A separate TSV file of likely causal SNPs with format '[coloc_id].causal_snps.tsv'
                       
  <coloc_threshold>  : Threshold for the H4 posterior probability to consider to the coloc significant (between 0 and 1)
```
