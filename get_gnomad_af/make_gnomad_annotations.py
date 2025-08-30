'''
Author: David Wu (Xing Lab)
Date: 2024.08.07

This is a script designed to take as input the annotated vcf with gnomad AF values from annovar and aggregate them 
into a single tsv file mapping variants to their gnomad AF values (both genome and exome)
'''


# Load required packages
import argparse
import collections
import os
import pandas as pd
from cyvcf2 import VCF


def main():
    message = """Generates a tsv file mapping variants to their gnomad AF values from an annovar annotated vcf with gnomad AF values"""
    parser = argparse.ArgumentParser(description=message)

    parser.add_argument('-i', metavar='/path/to/input/vcf', required=True,
        help="""Path to vcf output by annovar""")
    parser.add_argument('-o', metavar='/path/to/output/file', required=True,
        help='Path to the output tsv file')

    # Parse command-line arguments
    args = parser.parse_args()
    vcf, outfile = args.i, args.o

    # Make sure that the output file provided can be written to
    try:
        output = open(outfile, 'w+')
        output.close()
        os.remove(outfile)
    except:
        raise Exception("The output file %s cannot be written to." % outfile)

    # Initialize tracker data and output data structures
    used_variants = set()
    df_dict_gnomad = collections.defaultdict(list)

    # Process input vcf
    print("Reading in input annovar vcf file...")
    for variant in VCF(vcf):
        # Extract variant info
        chrom = variant.CHROM
        pos = str(variant.POS)
        ref = variant.REF
        alts = variant.ALT
        info = variant.INFO

        # Check to see if there are any multialleic sites in the VCF
        if len(alts) > 1:
            raise Exception(f"VCF {vcf_file} has an multiallelic site at this line: {line.strip()}\nPlease ensure your VCF does not have multiallelic sites.")

        # Set alt to only alt allele
        alt = alts[0]
        
        # Process INFO column, which contains the gnomad information about the variant
        gnomad4_exome_af = info['gnomad40_exome_AF']
        gnomad4_genome_af = info['gnomad40_genome_AF']

        variant = (chrom, pos, ref, alt)

        # Make sure variant has not been seen before
        assert variant not in used_variants
        used_variants.add(variant)

        # Update dict storing variant to gnomad AFs
        df_dict_gnomad['Variant'].append(':'.join(variant))
        df_dict_gnomad['gnomAD4 Exome AF'].append(gnomad4_exome_af)
        df_dict_gnomad['gnomAD4 Genome AF'].append(gnomad4_genome_af)

    print("Writing output file...")
    gnomad_df = pd.DataFrame.from_dict(df_dict_gnomad)
    gnomad_df.to_csv(outfile, sep='\t', index=False)
    print("Done")


if __name__ == '__main__':
    main()
