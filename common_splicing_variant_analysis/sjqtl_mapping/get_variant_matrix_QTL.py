'''
Author: David Wu (Xing Lab)
Date: 2025.07.15

This is a script designed to read in a VCF files representing variants from samples and generate a tsv file
tsv file with rows as variants and columns as samples, which each entry specifying the number of copies of 
the corresponding sample has for that corresponding variant. Notably, if for variant X a sample B has another variant C
that overlaps in position with variant X, that sample's entry for variant X will be NaN. 
'''


# Load required packages
import argparse
import collections
import math
import os
import pandas as pd
import sys
from cyvcf2 import VCF


# Only allowed genotype values
ALLOWED_GTs = set([0, 1])

# List of autosomes that we are interested in
chroms = set([
     'chr1',
     'chr10',
     'chr11',
     'chr12',
     'chr13',
     'chr14',
     'chr15',
     'chr16',
     'chr17',
     'chr18',
     'chr19',
     'chr2',
     'chr20',
     'chr21',
     'chr22',
     'chr3',
     'chr4',
     'chr5',
     'chr6',
     'chr7',
     'chr8',
     'chr9',
])


def main():
    message = """Generates a tsv file with rows as variants and columns as samples, which each entry specifying the number of copies of the corresponding 
                 sample has for that corresponding variant."""
    parser = argparse.ArgumentParser(description=message)

    parser.add_argument('-v', metavar='/path/to/input/VCF/file', required=True,
        help="""Input VCF file containing all variants for all samples in your QTL population""")
    parser.add_argument('-o', metavar='/path/to/output/file', required=True,
        help='Path to the output tsv file')

    # Parse command-line arguments
    args = parser.parse_args()
    input_vcf, outfile = args.v, args.o

    print("Processing input VCF file...", file=sys.stderr)
    # Initialize output df dictionary to hold info to make the final output file
    out_df_dict = collections.defaultdict(dict)
    
    # Make vcf object from the cyvcf2 library function VCF()
    vcf = VCF(input_vcf, strict_gt=True)

    # Get all samples in this VCF
    samples = vcf.samples

    # Counter to keep track of the number of variant records that we processed
    counter = 0

    # Read in VCF and extract variant information
    for variant in vcf:
        # Print status update every 1 million variants processed
        if counter % 1000000 == 0 and counter != 0:
            print(f"Processed {counter} variants...", file=sys.stderr)

        # Extract basic variant info
        chrom = variant.CHROM
        
        # Check if variant is in the correct chromosomes
        if chrom in chroms:
            pos = str(variant.POS)
            ref = variant.REF
            alts = variant.ALT

            # Ensure that the vcf has no multiallelic sites
            assert len(alts) == 1, "There are multiple ALTs found in a variant. Please make sure your VCF is biallelic"

            # Get the one alt for this variant
            alt = alts[0]

            # Do not consider "*" variants
            if alt != '*':
                # Extract genotype information
                genotypes = variant.genotypes

                # Iterate over all indices that represent indicies to positions in the genotype list
                for sample_index in range(len(genotypes)):
                    # Get sample name
                    sample = samples[sample_index]

                    # Get the genotype for that sample
                    sample_genotype = genotypes[sample_index]

                    # Get rid of the ending boolean representing whether or not the sample is phased because
                    # we don't need that information
                    sample_genotype = sample_genotype[:-1]

                    # Make sure that the sample has no missing genotype information for this patient
                    if -1 not in sample_genotype:
                        # Make sure sample is diploid at this site
                        assert len(sample_genotype) == 2, "A sample is not diploid at a variant site. Please make sure your VCF only contains diploid sites"

                        # Make sure genotypes are valid
                        assert len(set(sample_genotype) - ALLOWED_GTs) == 0, 'GT field contains something other than ".", "0", or "1", which is not allowed'
                        
                        # Make the full variant ID from the variant info in the VCF
                        variant = f"{chrom}:{pos}:{ref}:{alt}"

                        # Make sure variant info hasn't been stored before
                        assert variant not in out_df_dict[sample]

                        # Store variant count for this variant in this sample
                        out_df_dict[sample][variant] = sum(sample_genotype)
                        
        counter += 1

    # Write results to output file
    print("Writing to output file...", file=sys.stderr)
    # Convert out_df_dict to pandas dataframe and then write the pandas dataframe to the output file as tsv file
    out_df = pd.DataFrame(out_df_dict)
    out_df.to_csv(outfile, sep='\t')
    print("Done", file=sys.stderr)


if __name__ == '__main__':
    main()
