'''
Author: David Wu (Xing Lab)
Date: 2024.08.07

Get a list of independent signals from SUSIE results
'''


# Load required packages
import argparse
import collections
import pandas as pd
import os
from tqdm import *


def main():
    message = """Get a list of independent signals from SuSiE results"""
    parser = argparse.ArgumentParser(description=message)

    # Add arguments to parser
    parser.add_argument('-i', metavar='/path/to/SUSIE/output/files/dir', required=True,
        help='Path to the directory containing all SuSiE output files')
    parser.add_argument('-sjQTL_results', metavar='/path/to/significant/sjQTL/results', required=True,
        help='Path to the output of select_significant_sjQTL_results.py')
    parser.add_argument('-o', metavar='/path/to/output/file', required=True,
        help='Output file to write list of variants representing independent signals to')

    # Parse command-line arguments
    args = parser.parse_args()

    input_dir = args.i
    sjQTL_results_file = args.sjQTL_results
    output_file = args.o

    print("Reading in sjQTL results file...")
    sjQTL_results_df = pd.read_csv(sjQTL_results_file, sep='\t')
    significant_sjQTL_variants = set(sjQTL_results_df['Variant'])

    print("Reading in SUSIE output files...")
    all_files = os.listdir(input_dir)
    variant_to_sjs = collections.defaultdict(set)
    for susie_file in tqdm(all_files):
        sj = susie_file.split('.')[0]
        susie_results_df = pd.read_csv(f"{input_dir}/{susie_file}", sep=' ')
        susie_results_df['Variant'] = [variant[1:] for variant in susie_results_df['ID']]
        susie_results_df = susie_results_df.loc[susie_results_df['Variant'].isin(significant_sjQTL_variants)]
        credible_sets = set(susie_results_df['cs'])
        for credible_set in credible_sets:
            cs_df = susie_results_df.loc[susie_results_df['cs'] == credible_set]
            cs_df = cs_df.sort_values(by=['variable_prob'], ascending=False)
            variant = cs_df.iloc[0]['Variant']
            variant_to_sjs[variant].add(sj)

    print("Writing to output file...")
    with open(output_file, 'w+') as output:
        for variant in variant_to_sjs:
            for sj in variant_to_sjs[variant]:
                output.write(f'{variant}\t{sj}\n')

    print("Done")


if __name__ == '__main__':
    main()
