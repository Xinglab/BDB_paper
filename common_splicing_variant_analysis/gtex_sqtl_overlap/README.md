# GTEx sQTL overlap analysis

This analysis compares sjQTLs discovered from lrRNA-seq data to GTEx sQTLs. This assumes that you have already performed sjQTL analysis.

## Dependencies

**Tools:**

* Python
    * [pandas](https://pandas.pydata.org/)
    * [pyarrow](https://arrow.apache.org/docs/python/index.html)
    * [tqdm](https://github.com/tqdm/tqdm)

## Scripts (included in this folder)

* [get_all_tested_sqtls_gtex_per_tissue.py](https://github.com/Xinglab/BDB_paper/blob/main/common_splicing_variant_analysis/gtex_sqtl_overlap/get_all_tested_sqtls_gtex_per_tissue.py)
* [get_gtex_sQTL_overlap.py](https://github.com/Xinglab/BDB_paper/blob/main/common_splicing_variant_analysis/gtex_sqtl_overlap/get_gtex_sQTL_overlap.py)

## Databases

* GTEx significant sQTLs (across tissues)
    * Download them [here](https://storage.googleapis.com/adult-gtex/bulk-qtl/v10/single-tissue-cis-qtl/GTEx_Analysis_v10_sQTL.tar)
* GTEx all tested sQTLs (across tissues)
    * Download them [here](https://console.cloud.google.com/storage/browser/gtex-resources/GTEx_Analysis_v10_QTLs/GTEx_Analysis_v10_sQTL_all_associations?pageState=(%22StorageObjectListTable%22:(%22f%22:%22%255B%255D%22))&invt=Abt4kg) 

## Steps:

**1. Get all tested sQTL associations per tissue**

First, we must get all GTEx variants tested for their potential to be sQTLs. After downloading all tested GTEx sQTLs, you will see that there is one parquet file per tissue containing all tested sQTLs for that tissue. On each of these files, run the script ```get_all_tested_sqtls_gtex_per_tissue.py``` to extract a list of all variants tested for their potential to be an sQTL in that tissue.

Here is the usage of this python script:

```
usage: get_all_tested_sqtls_gtex_per_tissue.py [-h] -i /path/to/GTEx/parquet/file -o /path/to/output/file

Extract all (gene, variant) pairs tested for a given GTEx parquet file

options:
  -h, --help            show this help message and exit
  -i /path/to/GTEx/parquet/file
                        Path to parquet file containing tissue sQTL association information from GTEx
  -o /path/to/output/file
                        Path to the output file
```

**2. Perform GTEx sQTL overlap analysis**

With the output of the previous step and all signficiant GTEx sQTLs, run the script ```get_gtex_sQTL_overlap.py``` to see the overlap between sjQTLs discovered using lrRNA-seq data and GTEx sQTLs.

Here is the usage of this python script:

```
usage: get_gtex_sQTL_overlap.py [-h] -all_sjQTLs /path/to/all/sjQTLs/data
                                -sig_sjQTLs /path/to/significant/sjQTLs/data -gtex_data_dir /path/to/GTEx/dir
                                -sj_to_genes_file /path/to/sj/to/genes/file

Find overlap and nonoverlap between long-read sjQTLs and GTEx sQTLs

options:
  -h, --help            show this help message and exit
  -all_sjQTLs /path/to/all/sjQTLs/data
                        Path to the output of collate_QTL_results.py representing all tested sjQTLs
  -sig_sjQTLs /path/to/significant/sjQTLs/data
                        Path to the output of select_significant_sjQTL_results.py representing signficiant sjQTLs
  -gtex_data_dir /path/to/GTEx/dir
                        Path to directory containing significant GTEx sQTL assocation parquet files and files
                        generated from get_all_tested_sqtls_gtex_per_tissue.py
  -sj_to_genes_file /path/to/sj/to/genes/file
                        Path to the splice junction to gene file mapping produced by
                        quantify_splice_junction_usage.counts.py
```

This script will print sjQTL and GTEx sQTL overlap information per tissue and across all tissues.
