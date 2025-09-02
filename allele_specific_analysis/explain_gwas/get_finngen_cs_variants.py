'''
Author: David Wu (Xing Lab)
Date: 2024.08.07

Given FinnGen GWAS data, generates one output file

Output files:
1. A tsv file that contains all FinnGen variants that are in credible sets for phenotypes
'''

# Load required packages
import argparse
import collections
import os
import pandas as pd
from tqdm import *


def main():
    message = """Generates files that will be used in the FinnGen sjQTL GWAS colocalization pipeline"""
    parser = argparse.ArgumentParser(description=message)

    # Add arguments to parser
    parser.add_argument('--finngen_susie_dir', metavar='/path/to/input/directory/containing/all/FinnGen/SUSIE/results', required=True,
        help='Path to the directory containing FinnGen SuSiE fine-mapping results for each GWAS in FinnGen')
    parser.add_argument('-o', metavar='/path/to/credible/set/variants/output/file', required=True,
        help='Path to the file to write the information about credible set variants')

    # Parse command-line arguments
    args = parser.parse_args()
    finngen_susie_dir = args.finngen_susie_dir

    # Output files
    OUTPUT_FILE = args.o

    print("Processing SUSIE files...")
    all_phenotypes = [element.split('.')[0] for element in os.listdir(finngen_susie_dir) if element.endswith('.snp.bgz')]

    # Get phenotype to lead SUSIE variant mappings
    output_file = open(OUTPUT_FILE, 'w+')
    for phenotype in tqdm(all_phenotypes):
        # Read in file
        susie_cs_df = pd.read_csv(finngen_susie_dir + phenotype + '.SUSIE.cred.bgz', compression='gzip', sep='\t')
        assert len(set(susie_cs_df['trait'])) == 1

        # Only use FinnGen credible sets with high purity
        susie_cs_df = susie_cs_df.loc[susie_cs_df['low_purity'] == False]

        # Get the credible sets for each region
        region_cs_pairs = set()
        for region, cs in zip(susie_cs_df['region'], susie_cs_df['cs']):
            region_cs_pairs.add((region, cs))

        # Read in SUSIE snp information
        susie_variant_info_df = pd.read_csv(finngen_susie_dir + phenotype + '.SUSIE.snp.bgz', compression='gzip', sep='\t')
        # Only consider variants in a credible set
        susie_variant_info_df = susie_variant_info_df.loc[susie_variant_info_df['cs'] != -1]

        # Get variants for each unique credible set
        variant_to_phenotype_to_credible_set_info = dict()
        for row in susie_variant_info_df.itertuples():
            region = row[2]
            variant = 'chr' + row[3]
            variant_tokens = variant.split(':')
            variant_ref = variant_tokens[2]
            variant_alt = variant_tokens[3]
            allele1 = row[7]
            allele2 = row[8]
            assert variant_ref == allele1
            assert variant_alt == allele2
            cs = row[16]
            key = (region, cs)
            if key in region_cs_pairs:
                output_file.write(f"{variant}\t{phenotype}\t{region}\t{cs}\n")
    output_file.close()
    print("Done")


if __name__ == '__main__':
    main()
