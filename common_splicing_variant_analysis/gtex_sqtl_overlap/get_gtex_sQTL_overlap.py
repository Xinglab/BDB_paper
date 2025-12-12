'''
Author: David Wu (Xing Lab)
Date: 2025.07.15

Given a set of sjQTLs from long read data and sQTLs from GTEx, find the overlap and nonoverlap

Prints the number of unique sjQTLs from long read, unique sQTLs from GTEx, and overlap
'''

import argparse
import collections
import os
import pandas as pd
import pickle
from tqdm import *


def main():
    message = """Find overlap and nonoverlap between long-read sjQTLs and GTEx sQTLs"""
    parser = argparse.ArgumentParser(description=message)

    parser.add_argument('-all_sjQTLs', metavar='/path/to/all/sjQTLs/data', required=True,
        help='Path to the output of collate_QTL_results.py representing all tested sjQTLs')
    parser.add_argument('-sig_sjQTLs', metavar='/path/to/significant/sjQTLs/data', required=True,
        help='Path to the output of select_significant_sjQTL_results.py representing signficiant sjQTLs')
    parser.add_argument('-gtex_data_dir', metavar='/path/to/GTEx/dir', required=True,
        help='Path to directory containing significant GTEx sQTLs parquet files and files generated from get_all_tested_sqtls_gtex_per_tissue.py')
    parser.add_argument('-sj_to_genes_file', metavar='/path/to/sj/to/genes/file', required=True,
        help='Path to the splice junction to gene file mapping produced by make_splice_junction_usage_matrix.counts.py')
    parser.add_argument('-o', metavar='/path/to/output/file', required=True,
        help='Output TSV file to write results to')

    # Parse command-line arguments
    args = parser.parse_args()

    all_sjQTLs_file = args.all_sjQTLs
    sig_sjQTLs_file = args.sig_sjQTLs
    gtex_dir = args.gtex_data_dir
    sj_to_genes_file = args.sj_to_genes_file
    output_file = args.o

    # Read in significant GTEx sQTLs
    print("Getting significant GTEx sQTLs...")
    gtex_sig_gene_variant_pairs_to_tissues = collections.defaultdict(set)
    gtex_sig_gene_variant_pairs = set()
    significant_sqtl_files = [gtex_dir + '/' + element for element in os.listdir(gtex_dir) if element.endswith('.signif_pairs.parquet')]
    for significant_sqtl_file in tqdm(significant_sqtl_files):
        tissue = significant_sqtl_file.split('.')[0].split('/')[-1]
        df = pd.read_parquet(significant_sqtl_file)
        df['Variant'] = [':'.join(element.split('_')[:-1]) for element in df['variant_id']]
        df['Gene'] = [element.split('.')[0] for element in df['gene_id']]
        significant_variants = set(df['Variant'])
        for variant, gene in zip(df['Variant'], df['Gene']):
            gtex_sig_gene_variant_pairs.add((gene, variant))
            gtex_sig_gene_variant_pairs_to_tissues[(gene, variant)].add(tissue)

    # Read in all GTEx sQTL associations
    print("Getting all GTEx tested sQTLs...")
    tissue_to_variants_tested = collections.defaultdict(lambda : collections.defaultdict(set))
    gtex_gene_to_variants_tested = collections.defaultdict(set)
    all_sqtls_files = [gtex_dir + '/' + element for element in os.listdir(gtex_dir) if element.endswith('.txt')]
    for all_sqtls_file in tqdm(all_sqtls_files):
        tissue = all_sqtls_file.split('.')[0]
        with open(all_sqtls_file) as f:
            for line in f:
                tokens = line.strip().split()
                gene = tokens[0]
                variant = tokens[1]
                gtex_gene_to_variants_tested[gene].add(variant)
                tissue_to_variants_tested[tissue][gene].add(variant)

    print("Processing sjQTL data...")
    # Read in sjQTL data
    sjQTL_results_df = pd.read_csv(all_sjQTLs_file, sep='\t')
    sjQTL_results_sig_df = pd.read_csv(sig_sjQTLs_file, sep='\t')

    # Read in sj to genes files
    sj_to_genes = collections.defaultdict(set)
    with open(sj_to_genes_file) as f:
        for line in f:
            tokens = line.strip().split()
            sj = tokens[0]
            gene = tokens[1]
            sj_to_genes[sj].add(gene)

    # Process sjQTL data
    sjqtl_gene_to_variants_tested = collections.defaultdict(set)
    sjqtl_gene_to_variants_pairs = set()
    for sj, variant in tqdm(zip(sjQTL_results_df['Splice Junction'], sjQTL_results_df['Variant']), total=sjQTL_results_df.shape[0]):
        for gene in sj_to_genes[sj]:
            sjqtl_gene_to_variants_tested[gene].add(variant)
            sjqtl_gene_to_variants_pairs.add((gene, variant))

    # Get significant sjQTL pairs
    sjqtl_sig_gene_variant_pairs = set()
    for row in tqdm(sjQTL_results_sig_df.itertuples(), total=sjQTL_results_sig_df.shape[0]):
        sjqtl = row[1]
        sj = row[2]
        for gene in sj_to_genes[sj]:
            sjqtl_sig_gene_variant_pairs.add((gene, sjqtl))

    # Write to ouput file
    print("Writing to output file...")
    output_fd = open(output_file, 'w+')
    output_fd.write("Variant\tGene\tSignificant sjQTL?\tSignificant in these GTEx Tissues\n")
    for pair in tqdm(gtex_sig_gene_variant_pairs | sjqtl_sig_gene_variant_pairs):
        gene, variant = pair
        output_fd.write(f"{variant}\t{gene}\t")
        if pair in sjqtl_sig_gene_variant_pairs:
            output_fd.write(f"Yes\t")
        else:
            output_fd.write(f"No\t")

        if pair in gtex_sig_gene_variant_pairs_to_tissues:
            output_fd.write(f"{','.join(sorted(gtex_sig_gene_variant_pairs_to_tissues[pair]))}\t")
        elif variant not in gtex_gene_to_variants_tested[gene]:
            output_fd.write(f"Not tested in GTEx\t")
        else:
            output_fd.write(f"Not significant in any GTEx tissue\t")
        output_fd.write('\n')
    output_fd.close()

    # Get common genes in GTEx and sjQTL analysis
    print("Perform variant analysis per tissue and for all tissues...")
    for tissue in tissue_to_variants_tested:
        # For each tissue, get the number of overlapping significant (gene, variant) sQTL relationships
        print(tissue)
        tissue_variants_tested = tissue_to_variants_tested[tissue]
        common_genes = set(sjqtl_gene_to_variants_tested.keys()) & set(tissue_variants_tested.keys())
        gene_to_common_variant_pairs = collections.defaultdict(set)
        common_gene_variant_pairs = set()
        for gene in tqdm(common_genes):
            common_variants = sjqtl_gene_to_variants_tested[gene] & tissue_variants_tested[gene]
            gene_to_common_variant_pairs[gene] = common_variants
            common_gene_variant_pairs |= set([(gene, variant) for variant in common_variants])
        print(f"Number of common (gene, variant) pairs: {len(common_gene_variant_pairs)}")

        gtex_sig_gene_variant_pairs_final = gtex_sig_gene_variant_pairs & common_gene_variant_pairs
        sjqtl_sig_gene_variant_pairs_final = sjqtl_sig_gene_variant_pairs & common_gene_variant_pairs

        print(f"Number of significant GTEx (gene, variant) pairs: {len(gtex_sig_gene_variant_pairs_final)}")
        print(f"Number of significant sjQTL (gene, variant) pairs: {len(sjqtl_sig_gene_variant_pairs_final)}")
        print(f"Number of overlapping significant GTEx and sjQTL (gene, variant) pairs: {len(sjqtl_sig_gene_variant_pairs_final & gtex_sig_gene_variant_pairs_final)}")
        print(f"Number of unique significant sjQTL (gene, variant) pairs: {len(sjqtl_sig_gene_variant_pairs_final - gtex_sig_gene_variant_pairs_final)}")
        print(f"Number of unique significant GTEx (gene, variant) pairs: {len(gtex_sig_gene_variant_pairs_final - sjqtl_sig_gene_variant_pairs_final)}")
        print()
        print()
        print(f"Number of raw significant sjQTL (gene, variant) pairs: {len(sjqtl_sig_gene_variant_pairs)}")
        print(f"Number of significant sjQTL (gene, variant) pairs not tested in GTEx: {len(sjqtl_sig_gene_variant_pairs - sjqtl_sig_gene_variant_pairs_final)}")

    print("All tissues")
    common_genes = set(sjqtl_gene_to_variants_tested.keys()) & set(gtex_gene_to_variants_tested.keys())
    gene_to_common_variant_pairs = collections.defaultdict(set)
    common_gene_variant_pairs = set()
    for gene in tqdm(common_genes):
        common_variants = sjqtl_gene_to_variants_tested[gene] & gtex_gene_to_variants_tested[gene]
        gene_to_common_variant_pairs[gene] = common_variants
        common_gene_variant_pairs |= set([(gene, variant) for variant in common_variants])
    print(f"Number of common (gene, variant) pairs: {len(common_gene_variant_pairs)}")

    gtex_sig_gene_variant_pairs_final = gtex_sig_gene_variant_pairs & common_gene_variant_pairs
    sjqtl_sig_gene_variant_pairs_final = sjqtl_sig_gene_variant_pairs & common_gene_variant_pairs

    print(f"Number of significant GTEx (gene, variant) pairs: {len(gtex_sig_gene_variant_pairs_final)}")
    print(f"Number of significant sjQTL (gene, variant) pairs: {len(sjqtl_sig_gene_variant_pairs_final)}")
    print(f"Number of overlapping significant GTEx and sjQTL (gene, variant) pairs: {len(sjqtl_sig_gene_variant_pairs_final & gtex_sig_gene_variant_pairs_final)}")
    print(f"Number of unique significant sjQTL (gene, variant) pairs: {len(sjqtl_sig_gene_variant_pairs_final - gtex_sig_gene_variant_pairs_final)}")
    print(f"Number of unique significant GTEx (gene, variant) pairs: {len(gtex_sig_gene_variant_pairs_final - sjqtl_sig_gene_variant_pairs_final)}")
    print()
    print()
    print(f"Number of raw significant sjQTL (gene, variant) pairs: {len(sjqtl_sig_gene_variant_pairs)}")
    print(f"Number of significant sjQTL (gene, variant) pairs not tested in GTEx: {len(sjqtl_sig_gene_variant_pairs - sjqtl_sig_gene_variant_pairs_final)}")
    print("End of Report")
    print("Done")


if __name__ == '__main__':
    main()
