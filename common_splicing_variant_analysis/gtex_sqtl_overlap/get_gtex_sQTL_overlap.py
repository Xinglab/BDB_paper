'''
Author: David Wu (Xing Lab)
Date: 2025.07.15

Given a set of SJs with significant variant associations from long read data and introns with significant variant associations from GTEx, find the overlap and nonoverlap

Prints the number of unique SJs from long read, unique introns from GTEx, and overlap between the two
'''

import argparse
import collections
import os
import pandas as pd
import pickle
from tqdm import *


def main():
    message = """Find overlap and nonoverlap between long-read sjQTL SJs and GTEx introns with significant variant associations"""
    parser = argparse.ArgumentParser(description=message)

    parser.add_argument('-all_sjQTLs', metavar='/path/to/all/sjQTLs/data', required=True,
        help='Path to the output of collate_QTL_results.py representing all tested SJs in sjQTL analysis')
    parser.add_argument('-sig_sjQTLs', metavar='/path/to/significant/sjQTLs/data', required=True,
        help='Path to the output of get_independent_signals.py representing independent sjQTL signals')
    parser.add_argument('-gtex_data_dir', metavar='/path/to/GTEx/dir', required=True,
        help='Path to directory containing significant GTEx sQTLs parquet files and files generated from get_all_tested_sqtls_gtex_per_tissue.py')
    parser.add_argument('-o', metavar='/path/to/output/file', required=True,
        help='Output TSV file to write results to')

    # Parse command-line arguments
    args = parser.parse_args()

    all_sjQTLs_file = args.all_sjQTLs
    sig_sjQTLs_file = args.sig_sjQTLs
    gtex_dir = args.gtex_data_dir
    output_file = args.o

    # Read in significant GTEx sQTLs
    print("Getting significant GTEx sQTLs...")
    gtex_sig_sjs_to_tissues = collections.defaultdict(set)
    gtex_tissue_to_sig_sjs = collections.defaultdict(set)
    gtex_sig_sjs = set()
    significant_sqtl_files = [gtex_dir + '/' + element for element in os.listdir(gtex_dir) if element.endswith('.signif_pairs.parquet')]
    for significant_sqtl_file in tqdm(significant_sqtl_files):
        tissue = significant_sqtl_file.split('.')[0].split('/')[-1]
        df = pd.read_parquet(significant_sqtl_file)
        phenotypes = set(df['phenotype_id'])
        for phenotype in phenotypes:
            tokens = phenotype.split(':')
            chrom = tokens[0]
            start = int(tokens[1]) + 1
            end = int(tokens[2]) - 1
            cluster_id = tokens[3]
            strand = cluster_id[-1]
            sj = f"{chrom}_{start}_{end}_{strand}"
            gtex_sig_sjs_to_tissues[sj].add(tissue)
            gtex_tissue_to_sig_sjs[tissue].add(sj)
            gtex_sig_sjs.add(sj)

    # Read in all GTEx sQTL associations
    print("Getting all GTEx tested sQTLs...")
    gtex_tissue_to_sjs_tested = collections.defaultdict(set)
    gtex_sjs_tested = set()
    all_sqtls_files = [gtex_dir + '/' + element for element in os.listdir(gtex_dir) if element.endswith('.txt')]
    for all_sqtls_file in tqdm(all_sqtls_files):
        tissue = all_sqtls_file.split('.')[0].split('/')[-1]
        with open(all_sqtls_file) as f:
            for line in f:
                sj = line.strip()
                gtex_tissue_to_sjs_tested[tissue].add(sj)
                gtex_sjs_tested.add(sj)

    print("Processing sjQTL data...")
    # Read in sjQTL data
    sjQTL_results_df = pd.read_csv(all_sjQTLs_file, sep='\t')
    sjQTL_results_sig_df = pd.read_csv(sig_sjQTLs_file, sep='\t', names=['Variant', 'Splice Junction'])

    # Process sjQTL data
    sjqtl_sjs_tested = set(sjQTL_results_df['Splice Junction'])

    # Get significant sjQTL pairs
    sjqtl_sig_sjs = set(sjQTL_results_sig_df['Splice Junction'])

    # Write to ouput file
    print("Writing to output file...")
    output_fd = open(output_file, 'w+')
    output_fd.write("Splice Junction\tSignificant in sjQTL analysis?\tSignificant in these GTEx Tissues\n")
    for sj in tqdm(sjqtl_sig_sjs | gtex_sig_sjs):
        output_fd.write(f"{sj}\t")
        if sj in sjqtl_sig_sjs:
            output_fd.write(f"Yes\t")
        else:
            output_fd.write(f"No\t")

        if sj in gtex_sig_sjs:
            output_fd.write(f"{','.join(sorted(gtex_sig_sjs_to_tissues[sj]))}\t")
        elif sj not in gtex_sjs_tested:
            output_fd.write(f"Not tested in GTEx\t")
        else:
            output_fd.write(f"Not significant in any GTEx tissue\t")
        output_fd.write('\n')
    output_fd.close()

    # Get common SJs/introns in GTEx and sjQTL analysis
    print("Perform SJ/intron analysis per tissue and for all tissues...")
    for tissue in gtex_tissue_to_sjs_tested:
        # For each tissue, get the number of overlapping GTEx introns with a significant variant and sjQTL SJs with a significant variant
        print(tissue)
        tissue_sjs_tested = gtex_tissue_to_sjs_tested[tissue]

        common_sjs = tissue_sjs_tested & sjqtl_sjs_tested
        print(f"Number of common SJs: {len(common_sjs)}")

        gtex_sig_sjs_final = gtex_tissue_to_sig_sjs[tissue] & common_sjs
        sjqtl_sig_sjs_final = sjqtl_sig_sjs & common_sjs

        print(f"Number of GTEx introns with significant variant: {len(gtex_sig_sjs_final)}")
        print(f"Number of sjQTL SJs with significant variant: {len(sjqtl_sig_sjs_final)}")
        print(f"Number of overlapping GTEx and sjQTL introns/SJs with significant variant: {len(gtex_sig_sjs_final & sjqtl_sig_sjs_final)}")
        print(f"Number of unique sjQTL SJs with significant variant: {len(sjqtl_sig_sjs_final - gtex_sig_sjs_final)}")
        print(f"Number of unique significant GTEx introns with significant variant: {len(gtex_sig_sjs_final - sjqtl_sig_sjs_final)}")
        print()
        print()
        print(f"Number of raw sjQTL SJs with significant variant: {len(sjqtl_sig_sjs)}")
        print(f"Number of sjQTL SJs with significant variant not tested in GTEx: {len(sjqtl_sig_sjs - sjqtl_sig_sjs_final)}")
        print()
        print()

    print()
    print()
    print("All tissues")
    common_sjs = gtex_sjs_tested & sjqtl_sjs_tested
    gtex_sig_sjs_final = gtex_sig_sjs & common_sjs
    sjqtl_sig_sjs_final = sjqtl_sig_sjs & common_sjs

    print(f"Number of common SJs: {len(common_sjs)}")
    print(f"Number of GTEx introns with significant variant: {len(gtex_sig_sjs_final)}")
    print(f"Number of sjQTL SJs with significant variant: {len(sjqtl_sig_sjs_final)}")
    print(f"Number of overlapping GTEx and sjQTL introns/SJs with significant variant: {len(gtex_sig_sjs_final & sjqtl_sig_sjs_final)}")
    print(f"Number of unique sjQTL SJs with significant variant: {len(sjqtl_sig_sjs_final - gtex_sig_sjs_final)}")
    print(f"Number of unique significant GTEx introns with significant variant: {len(gtex_sig_sjs_final - sjqtl_sig_sjs_final)}")
    print()
    print()
    print(f"Number of raw sjQTL SJs with significant variant: {len(sjqtl_sig_sjs)}")
    print(f"Number of sjQTL SJs with significant variant not tested in GTEx: {len(sjqtl_sig_sjs - sjqtl_sig_sjs_final)}")
    print("End of Report")
    print("Done")


if __name__ == '__main__':
    main()
