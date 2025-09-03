'''
Author: David Wu (Xing Lab)
Date: 2025.07.15

Given FinnGen GWAS data, generates one output file

Output files:
1. A tsv file that maps FinnGen phenotypes to their top lead variants for use in a later step in this pipeline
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
        help='Path to the directory containing FinnGen SUSIE fine-mapping results for each GWAS in FinnGen')
    parser.add_argument('--phenotype_to_variants', metavar='/path/to/phenotype/to/variants/output/file', required=True,
        help='Path to the file to write the mappings between phenotype to top variants for use in the next step')

    # Parse command-line arguments
    args = parser.parse_args()
    finngen_susie_dir = args.finngen_susie_dir

    # Output files
    OUTPUT_FILE = args.phenotype_to_variants

    print("Processing SUSIE files...")
    all_phenotypes = [element.split('.')[0] for element in os.listdir(finngen_susie_dir) if element.endswith('.snp.bgz')]

    # Get phenotype to lead SUSIE variant mappings
    phenotype_to_lead_variants = collections.defaultdict(set)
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

        # Get the top variant for each unique credible set
        region_cs_to_top_variant = dict()
        region_cs_to_top_variant_prob = dict()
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
            cs_prob = row[15]
            key = (region, cs)
            if key in region_cs_pairs:
                if key not in region_cs_to_top_variant or cs_prob > region_cs_to_top_variant_prob[key]:
                    region_cs_to_top_variant[key] = variant
                    region_cs_to_top_variant_prob[key] = cs_prob

        # For each phenotype, associate it will all top credible set variants
        for key in region_cs_to_top_variant:
            phenotype_to_lead_variants[phenotype].add(region_cs_to_top_variant[key])

    print("Writing output...")
    # Write to output file
    with open(OUTPUT_FILE, 'w+') as f:
        for phenotype in phenotype_to_lead_variants:
            for variant in phenotype_to_lead_variants[phenotype]:
                f.write(f"{phenotype}\t{variant}\n")
    print("Done")


if __name__ == '__main__':
    main()

