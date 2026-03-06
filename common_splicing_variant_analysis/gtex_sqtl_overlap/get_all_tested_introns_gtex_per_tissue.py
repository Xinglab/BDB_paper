'''
Author: David Wu (Xing Lab)
Date: 2025.07.15

Given the a parquet file containing all sQTL associations for a particular tissue, make a txt file containing all tested introns

Output files:

1. A txt file where each line is a tested intron
'''

import argparse
import collections
import os
import sys
import pandas as pd
from tqdm import *


def main():
    message = """Extract all introns tested for a given GTEx sQTL parquet file"""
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
    df = pd.read_parquet(infile, columns=['phenotype_id'], engine='pyarrow')
    phenotypes = set(df['phenotype_id'])
    introns = list()
    for phenotype in tqdm(phenotypes):
        tokens = phenotype.split(':')
        chrom = tokens[0]
        start = int(tokens[1]) + 1
        end = int(tokens[2]) - 1
        cluster_id = tokens[3]
        strand = cluster_id[-1]
        introns.append(f"{chrom}_{start}_{end}_{strand}")

    # Write to output file
    print("Writing to output file...")
    with open(outfile, 'w+') as f:
        for intron in introns:
            f.write(f"{intron}\n")
    print("Done")


if __name__ == '__main__':
    main()

