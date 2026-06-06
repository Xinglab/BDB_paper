'''
Author: David Wu (Xing Lab)
Date: 2025.07.15

This script enumerates all heterozygous variants in a vcf file
'''


# Load required packages
import argparse
import collections
from cyvcf2 import VCF
from tqdm import *


# Only allowed genotype values
ALLOWED_GTs = set([0, 1, 2])

# String used to represent a reference genotype call
REFERENCE_GT = "REF"


# Helper function to, given the information in a line of a VCF and a sample in that VCF, add
# variant count information to the provided empty defaultdict variants.
def extract_variants(alts, sample_genotypes, variants, variant_to_phase):
    # Make sure that the len of sample_genotypes is 3, which indicates that the sample is diploid at this site
    assert len(sample_genotypes) == 3, f"A sample is not diploid at this variant site: {variant_str}"

    # Make sure the variant is phased
    assert sample_genotypes[2], f"A phased sample is not phased at this variant site: {chrom}:{pos}"

    # Subset sample genotypes to exclude the boolean at the end that represents if phasing is available or not (we don't care about phasing)
    sample_genotypes = sample_genotypes[:2]

    # Make sure genotypes are valid
    assert len(set(sample_genotypes) - ALLOWED_GTs) == 0, 'GT field contains something other than "0", "1", "2", which is not allowed'

    # Iterate over genotypes and count them for the sample and store the counts in the input variable variants
    for genotype in sample_genotypes:
        if genotype == 0:
            # If genotype at this allele is reference
            variants[REFERENCE_GT] += 1
        elif genotype == 1 or genotype == 2:
            # If genotype at this allele is the alt
            variants[alts[genotype - 1]] += 1
        else:
            assert False, 'GT field contains something other than "0", "1", "2", which is not allowed'

    # Get phasing information of variants
    for phase in range(len(sample_genotypes)):
        genotype = sample_genotypes[phase]
        if genotype != 0:
            alt = alts[genotype - 1]

            assert alt not in sample_genotypes_to_phase

            variant_to_phase[alt] = phase


def main():
    message = """Generates list of phased heterogyzous variants present in a sample's vcf file"""
    parser = argparse.ArgumentParser(description=message)

    parser.add_argument('-v', metavar='/path/to/input/het/vcf', required=True,
        help='''Path to sample vcf. This file MUST contain only heterozygous phased variant calls. This VCF must contain the sample provided by the -s argument.''')
    parser.add_argument('-s', metavar='SAMPLE_ID', required=True,
         help='Name of the sample that the VCF file belongs to')
    parser.add_argument('-o', metavar='/path/to/output/file', required=True,
        help='Path to the output file')

    # Parse command-line arguments
    args = parser.parse_args()
    vcf_file, sample, outfile = args.v, args.s, args.o

    # Make vcf object from the cyvcf2 library function VCF()
    vcf = VCF(vcf_file, strict_gt=True)

    # Get all samples in this VCF
    samples = vcf.samples

    # Get index of sample in the VCF
    sample_index = samples.index(sample)

    # Open output file for writing
    output_file = open(outfile, 'w+')

    print("Processing input VCF...")
    # Iterate over lines of VCF
    for variant in vcf:
    	# Extract basic variant info
        chrom = variant.CHROM
        pos = str(variant.POS)
        ref = variant.REF
        alts = variant.ALT

        # Extract genotype information
        genotypes = variant.genotypes

        # Get the sample's variants and count of those variants at this position and phase of all variants
        sample_variants = collections.defaultdict(int)
        sample_variant_to_phase = dict()
        extract_variants(alts, genotypes[sample_index], sample_variants, sample_variant_to_phase)

        # Iterate over all alt variants discovered
        for alt in sample_variants:
            # Check if alt is not the reference base and that it is not "*"
            if alt != REFERENCE_GT and alt != '*':
                # Construct string representation of the variant
                sample_variant = f"{chrom}:{pos}:{ref}:{alt}"

                # Get phasing information for variant
                phase = sample_variant_to_phase[alt]

                # Get the number of copies the sample has
                sample_copies = sample_variants[alt]

                # Make sure that sample_copies is 1 since all these mutations are supposed to be het mutations
                assert sample_copies == 1

                # Get number of REF alleles sample has
                sample_ref_alleles = sample_variants[REFERENCE_GT] if REFERENCE_GT in sample_variants else 0

                # Get number of non REF non ALT alleles sample has
                sample_nonref_nonalt_alleles = sum([sample_variants[variant] for variant in sample_variants if variant != REFERENCE_GT and variant != alt])

                # Make sure that the site is heterozygous
                assert sample_ref_alleles + sample_nonref_nonalt_alleles == 1

                # Write validated variant to output file
                output_file.write(f"{sample_variant}\t{phase}\n")

    # Close output file
    output_file.close()
    print("Done")


if __name__ == '__main__':
    main()
