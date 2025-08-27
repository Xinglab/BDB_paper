'''
Author: David Wu (Xing Lab)
Date: 2024.08.07

Given the a parquet file containing all sQTL associations for a particular tissue, make a txt file containing that information

Output files:

1. A txt file with two columns, the first is the gene and the second is the variant tested
'''

import argparse
import collections
import os
import sys
import pandas as pd
from tqdm import *


def main():
    message = """Extract all (gene, variant) pairs tested for a given GTEx parquet file"""
    parser = argparse.ArgumentParser(description=message)

    parser.add_argument('-i', metavar='/path/to/GTEx/parquet/file', required=True,
        help='Path to parquet file containing tissue sQTL association information from GTEx')
    parser.add_argument('-o', metavar='/path/to/output/file', required=True,
        help='Path to the output file')

    # Parse command-line arguments
    args = parser.parse_args()

    infile = args.i
    outfile = args.o

    # Read in file
    print("Processing input file...")
    gene_to_variants = collections.defaultdict(set)
    df = pd.read_parquet(infile, columns=['variant_id', 'phenotype_id'], engine='pyarrow')
    for phenotype, variant in tqdm(zip(df['phenotype_id'], df['variant_id']), total=df.shape[0]):
        gene = phenotype.split(':')[-1].split('.')[0]
        variant_final = ':'.join(variant.split('_')[:-1])
        gene_to_variants[gene].add(variant_final)

    # Write to output file
    print("Writing to output file...")
    with open(outfile, 'w+') as f:
        for gene in tqdm(gene_to_variants):
            for variant in gene_to_variants[gene]:
                f.write(f"{gene}\t{variant}\n")
    print("Done")


if __name__ == '__main__':
    main()
    