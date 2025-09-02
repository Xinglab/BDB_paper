'''
Author: David Wu (Xing Lab)
Date: 2024.08.07

This is a script designed to read in VCF files representing variants from samples and their parents (if available) and generate a tsv file
containing a mapping between each variant and sample describing how many copies of that variant, reference sequence,
and other nonreference variants the sample has, and the same info for the sample's parents have (if applicable).
'''


# Load required packages
import argparse
import collections
import gzip
import math
import os
import pandas as pd
from cyvcf2 import VCF
from tqdm import *


# Only allowed genotype values
ALLOWED_GTs = set([-1, 0, 1])

# String used to represent a reference genotype call
REFERENCE_GT = "REF"

# String used to represent a missing genotype call
MISSING_GT = "MISSING"

# This is what cyvcf2 uses to represent a genotype that is completely missing
COMPLETELY_MISSING_GT = [-1, True]


# Function to check if the file is a gzipped file or not
def is_gz_file(filepath):
    with open(filepath, 'rb') as test_f:
        # Checks the magic number of a file to see if it is likely to be gzipped or not
        return test_f.read(2) == b'\x1f\x8b'


# Given a family and a directory containing vcf files, finds and returns the appropriate vcf file to use
# and throws an error if any inconsistencies are detected
def find_input_vcf(vcf_dir, family):
    # These are the two potential vcf files that can be used
    family_vcf = f"{vcf_dir}/{family}.vcf"
    family_vcf_gz = f"{vcf_dir}/{family}.vcf.gz"

    # Checks the validity of the VCF inputs
    if os.path.isfile(family_vcf) and os.path.isfile(family_vcf_gz):
        # Both a unzipped and zipped VCF file exists, which is an error
        raise Exception(f"""{family} was found to have two vcfs, {vcf_dir}/{family}.vcf and
                            {vcf_dir}/{family}.vcf.gz. Please ensure that there is only one vcf
                            in the input directory.""")
    elif os.path.isfile(family_vcf) and not os.path.isfile(family_vcf_gz):
        # Check if file is gzipped or not
        if is_gz_file(family_vcf):
            # The unzipped VCF seems to be a gzipped VCF, so throw error
            raise Exception(f"""The file {family_vcf} for {family} seems to be zipped when its
                                file extension indicates that it should not be""")
        else:
            # The unzipped VCF file is the one to use
            return family_vcf
    elif not os.path.isfile(family_vcf) and os.path.isfile(family_vcf_gz):
        # Check if file is gzipped or not
        if is_gz_file(family_vcf_gz):
            # The unzipped VCF file is the one to use
            return family_vcf_gz
        else:
            # The gzipped VCF seems to not be gzipped, so throw error
            raise Exception(f"""The file {family_vcf_gz} for {family} is unzipped when its
                                file extension indicates that it should be""")
    else:
        # No VCF was found, throw error
        raise Exception(f"No VCF file was found for {family} in directory {vcf_dir}")


# Function to make sure that input GNOMAD allele frequency filter is between 0 and 1, inclusive
def restricted_float(x):
    try:
        x = float(x)
    except ValueError:
        raise argparse.ArgumentTypeError("%r not a floating-point literal" % (x,))

    if x < 0.0 or x > 1.0:
        raise argparse.ArgumentTypeError("%r not in range [0.0, 1.0]"%(x,))
    return x


# Helper function to, given the information in a line of a VCF and a sample in that VCF, add
# variant count information to the provided empty defaultdict variants.
def extract_variants(variant_str, sample_genotypes, variants):
    # If variant is completely missing, add its info to variants
    if sample_genotypes == COMPLETELY_MISSING_GT:
        variants[MISSING_GT] = 2
    else:
        # Make sure that the len of sample_genotypes is 3, which indicates that the sample is diploid at this site
        assert len(sample_genotypes) == 3, f"A sample is not diploid at this variant site: {variant_str}"

        # Subset sample genotypes to exclude the boolean at the end that represents if phasing is available or not (we don't care about phasing)
        sample_genotypes = sample_genotypes[:2]

        # Make sure genotypes are valid
        assert len(set(sample_genotypes) - ALLOWED_GTs) == 0, 'GT field contains something other than ".", "0", or "1", which is not allowed'

        # Iterate over genotypes and count them for the sample and store the counts in the input variable variants
        for genotype in sample_genotypes:
            if genotype == 0:
                # If genotype at this allele is reference
                variants[REFERENCE_GT] += 1
            elif genotype == 1:
                # If genotype at this allele is the alt
                variants[variant_str] += 1
            elif genotype == -1:
                # If genotype at this allele is missing
                variants[MISSING_GT] += 1
            else:
                assert False, 'GT field contains something other than ".", "0", or "1", which is not allowed'


# Extracts variant information from a VCF file for a family and save the infomation to df_dict
def read_vcf(
        vcf_file,
        sample,
        sample_phased_vcf,
        father, mother,
        gnomad_blacklist,
        pathogenic_variant_to_annotation,
        df_dict,
        df_dict_pathogenic_variants,
        patient_to_variant_to_phase
    ):
    # Make vcf object from the cyvcf2 library function VCF()
    vcf = VCF(vcf_file, strict_gt=True)

    # Get all samples in this VCF
    samples = vcf.samples

    # If the sample has a defined father, get the father's index in the VCF
    father_index = None
    if father != '-9':
        # Get index of father
        father_index = samples.index(father)

    # Same thing for the mother as we did for the father
    mother_index = None
    if mother != '-9':
        mother_index = samples.index(mother)

    # Get index of sample in the VCF
    sample_index = samples.index(sample)

    # Stores variants that need phasing information
    variants_to_phase = set()

    # Read data from VCF file
    for variant in vcf:
        # Extract basic variant info
        chrom = variant.CHROM
        pos = str(variant.POS)
        ref = variant.REF
        alts = variant.ALT

        # Ensure that the vcf has no multiallelic sites
        assert len(alts) == 1, "There are multiple ALTs found in a variant. Please make sure your VCF is biallelic"

        # Get the one alt for this variant
        alt = alts[0]

        # Do not consider "*" variants
        if alt != '*':
            # Make variant string representation
            sample_variant = f"{chrom}:{pos}:{ref}:{alt}"

            # Extract genotype information
            genotypes = variant.genotypes

            # Get the sample's variants at this position
            sample_variants = collections.defaultdict(int)
            extract_variants(sample_variant, genotypes[sample_index], sample_variants)

            # Get the number of copies the sample has
            sample_copies = sample_variants[sample_variant]

            # We only care about the variant if the sample has one or more copies of it
            if sample_copies > 0:
                # Get number of REF alleles sample has
                sample_ref_alleles = sample_variants[REFERENCE_GT]

                # Dict mapping alleles father has to the count
                father_variants = collections.defaultdict(int)

                # If the sample has a defined father, get the father's variants at this position
                if father_index is not None:
                    # Get father's variant info
                    extract_variants(sample_variant, genotypes[father_index], father_variants)

                # Get number of REF alleles father has and set to math.nan if there is no parent data
                father_ref_alleles = father_variants[REFERENCE_GT] if father_index is not None else math.nan

                # Same thing for the mother as we did for the father
                mother_variants = collections.defaultdict(int)
                if mother_index is not None:
                    mother_missing = extract_variants(sample_variant, genotypes[mother_index], mother_variants)
                mother_ref_alleles = mother_variants[REFERENCE_GT] if mother_index is not None else math.nan

                # Check if variant passes GNOMAD filter or is a pathogenic variant
                if sample_variant not in gnomad_blacklist or sample_variant in pathogenic_variant_to_annotation:
                    # Get the number of copies of the variant in father and mother, and set to math.nan if there is no parent data or the parent has no info at that site
                    father_copies = father_variants[sample_variant] if father_index is not None else math.nan
                    mother_copies = mother_variants[sample_variant] if mother_index is not None else math.nan

                    # Get the count of missing variants at the same site, if applicable
                    # Set father or mother's values to math.nan if there is no parent data
                    sample_missing_variant_copies = sample_variants[MISSING_GT]
                    father_missing_variant_copies = father_variants[MISSING_GT] if father_index is not None else math.nan
                    mother_missing_variant_copies = mother_variants[MISSING_GT] if mother_index is not None else math.nan

                    # If variant passes GNOMAD filter, add its info to df_dict and variants_to_phase
                    if sample_variant not in gnomad_blacklist:
                        # Add info to df_dict
                        df_dict['Sample'].append(sample)
                        df_dict['Variant'].append(sample_variant)
                        df_dict['Sample Copies'].append(sample_copies)
                        df_dict['Father Copies'].append(father_copies)
                        df_dict['Mother Copies'].append(mother_copies)
                        df_dict['Sample Ref Allele Copies'].append(sample_ref_alleles)
                        df_dict['Father Ref Allele Copies'].append(father_ref_alleles)
                        df_dict['Mother Ref Allele Copies'].append(mother_ref_alleles)
                        df_dict['Sample Other Nonreference Allele Copies'].append(sample_missing_variant_copies)
                        df_dict['Father Other Nonreference Allele Copies'].append(father_missing_variant_copies)
                        df_dict['Mother Other Nonreference Allele Copies'].append(mother_missing_variant_copies)

                        variants_to_phase.add(sample_variant)

                    # If variant is a pathogenic variant, add its info to df_dict_pathogenic_variant and variants_to_phase
                    if sample_variant in pathogenic_variant_to_annotation:
                        # Get ClinVar data on this variant
                        clinvar_data = list(pathogenic_variant_to_annotation[sample_variant])

                        # Make strings containing clinical significances and genes associated with pathogenic variants
                        cln_sigs = ','.join([element[0] for element in clinvar_data])
                        cln_genes = ','.join([element[1] for element in clinvar_data])

                        # Add info to df_dict
                        df_dict_pathogenic_variants['Sample'].append(sample)
                        df_dict_pathogenic_variants['Variant'].append(sample_variant)
                        df_dict_pathogenic_variants['ClinVar CLNSIG(s)'].append(cln_sigs)
                        df_dict_pathogenic_variants['ClinVar Gene(s)'].append(cln_genes)
                        df_dict_pathogenic_variants['Sample Copies'].append(sample_copies)
                        df_dict_pathogenic_variants['Father Copies'].append(father_copies)
                        df_dict_pathogenic_variants['Mother Copies'].append(mother_copies)
                        df_dict_pathogenic_variants['Sample Ref Allele Copies'].append(sample_ref_alleles)
                        df_dict_pathogenic_variants['Father Ref Allele Copies'].append(father_ref_alleles)
                        df_dict_pathogenic_variants['Mother Ref Allele Copies'].append(mother_ref_alleles)
                        df_dict_pathogenic_variants['Sample Other Nonreference Allele Copies'].append(sample_missing_variant_copies)
                        df_dict_pathogenic_variants['Father Other Nonreference Allele Copies'].append(father_missing_variant_copies)
                        df_dict_pathogenic_variants['Mother Other Nonreference Allele Copies'].append(mother_missing_variant_copies)

                        variants_to_phase.add(sample_variant)

    # Read in phased variant VCF
    # Make vcf object from the cyvcf2 library function VCF()
    vcf = VCF(sample_phased_vcf, strict_gt=True)

    # Read data from VCF file
    for variant in vcf:
        # Extract basic variant info
        chrom = variant.CHROM
        pos = str(variant.POS)
        ref = variant.REF
        alts = variant.ALT

        # Index of 0 is the sample's genotypes
        genotypes = variant.genotypes[0]

        # Make sure that the len of sample_genotypes is 3, which indicates that the sample is diploid at this site
        assert len(genotypes) == 3, f"A phased sample is not diploid at this variant site: {chrom}:{pos}"
        assert genotypes[2], f"A phased sample is not phased at this variant site: {chrom}:{pos}"

        # Subset genotypes to exclude the boolean at the end that represents if phasing is available or not
        genotypes = genotypes[:2]

        # Get phasing information of variants
        for phase in range(len(genotypes)):
            genotype = genotypes[phase]
            if genotype != 0:
                alt = alts[genotype - 1]
                variant = f"{chrom}:{pos}:{ref}:{alt}"

                # If variant was previously processed succesfully, add its phase to patient_to_variant_to_phase
                if variant in variants_to_phase:
                    assert variant not in patient_to_variant_to_phase
                    patient_to_variant_to_phase[sample][variant] = phase


def main():
    message = """Generates a tsv file containing a mapping between each variant and sample describing how many copies of that variant the sample has, and
                 the number of copies of the variant the sample's parents have (if applicable) and a similiar tsv for pathogenic variants in each sample"""
    parser = argparse.ArgumentParser(description=message)

    parser.add_argument('-d', metavar='/path/to/directory/with/VCF/files', required=True,
        help="""Directory containing family VCF files and heterozygous phased VCFs of samples to analyze. Family VCF files must be in the format {FAMILY_ID}.vcf or {FAMILY_ID}.vcf.gz (but not both),
                where {FAMILY_ID} is the same as the "family_id" column in the input PED file. Heterozygous phased VCFs are generated by phase_variants_male.sh or phase_variants_female.sh.""")
    parser.add_argument('-p', metavar='/path/to/PED/file', required=True,
        help='Path to PED file containing samples to use for this script and parent information, if available')
    parser.add_argument('-g', metavar='/path/to/variant/gnomad/info', required=True,
        help='Path to the file generated by make_gnomad_annotations.py')
    parser.add_argument('-c', metavar='/path/to/input/clinvar/vcf', required=True,
        help="Path to clinvar vcf")
    parser.add_argument('--af_cutoff', required=True, type=restricted_float,
        help='GNOMAD allele frequency cutoff')
    parser.add_argument('-o', metavar='/path/to/output/file', required=True,
        help='Path to the output tsv file')
    parser.add_argument('--pathogenic_variants_out', metavar='/path/to/output/file', required=True,
        help='Path to the output pathogenic variants tsv file')

    # Parse command-line arguments
    args = parser.parse_args()
    vcf_dir, ped_file, gnomad_file, clinvar_vcf, gnomad_af_cutoff, outfile, outfile_pathogenic_variants = args.d, args.p, args.g, args.c, args.af_cutoff, args.o, args.pathogenic_variants_out

    print(f"GNOMAD AF cutoff: {gnomad_af_cutoff}")

    # Read in PED file to get all samples to process and the sample to mother/father mappings, if available.
    print("Reading in PED file...")
    all_families = set()
    family_to_sample = dict()
    sample_to_father = dict()
    sample_to_mother = dict()
    ped_df = pd.read_csv(ped_file, sep='\t')
    for index, row in ped_df.iterrows():
        # Get family id and add it it to all_families
        family_id = str(row['family_id'])
        all_families.add(family_id)

        # Get sample ID and associate the sample with a family id
        sample = str(row['individual_id'])
        family_to_sample[family_id] = sample

        # Get father and mother of sample
        sample_to_father[sample] = str(row['paternal_id'])
        sample_to_mother[sample] = str(row['maternal_id'])

    print("Reading GNOMAD information file...")
    # Data structure to store variants that have a gnomad AF above our threshold, which we will toss
    gnomad_blacklist = set()
    with open(gnomad_file) as f:
        # Skip header line
        f.readline()

        # Iterate over all lines and get variant to gnomad AF mappings
        for line in f:
            tokens = line.strip().split()
            variant = tokens[0]

            # If '.' is the value of the GNOMAD AF, the variant is not seen in GNOMAD and there has AF 0.0
            gnomad_exome_af = float(tokens[1]) if tokens[1] != '.' else 0.0
            gnomad_genome_af = float(tokens[2]) if tokens[2] != '.' else 0.0

            # Add variant to blacklist if either of its GNOMAD AFs is above the user provided threshold
            if max(gnomad_exome_af, gnomad_genome_af) > gnomad_af_cutoff:
                gnomad_blacklist.add(variant)

    # Set of clinvar variant annotations that we will accept
    accepted_labels = set(['Pathogenic/Likely_pathogenic', 'Likely_pathogenic', 'Pathogenic'])

    # Stores variant to annotation data
    pathogenic_variant_to_annotation = collections.defaultdict(set)

    print("Reading in ClinVar VCF...")
    # Iterate over lines of VCF
    for variant in VCF(clinvar_vcf):
        # ClinVar VCFs do not have the "chrom" prefix in their chromosome identifiers, so add it
        chrom = 'chr' + variant.CHROM

        # Extract variant info
        pos = str(variant.POS)
        ref = variant.REF
        alts = variant.ALT
        info = variant.INFO

        # Attempt to get the gene and variant annotation
        try:
            gene_info = info['GENEINFO']
            clinsigs = set(info['CLNSIG'].split('|'))

            # If variant annotation is one we are looking for, save it for later use
            if len(clinsigs & accepted_labels) > 0:
                for alt in alts:
                    for clinsig in clinsigs:
                        variant_ = f"{chrom}:{pos}:{ref}:{alt}"
                        pathogenic_variant_to_annotation[variant_].add((clinsig, gene_info))
        except:
            # Do dummy work if command fails
            dummy = 1

    print("Processing input family VCF files...")
    # Initialize dictionary to store variant info for each sample, including parents if available
    person_to_variant_to_info = collections.defaultdict(lambda : collections.defaultdict(dict))
    # Initialize output df dictionary to hold info to make the final output file
    df_dict = collections.defaultdict(list)
    # Initialize output df dictionary to hold info to make the final output file for pathogenic variants in the sample
    df_dict_pathogenic_variants = collections.defaultdict(list)
    # Initialize dictionary that will store the phase of each patient's mutations
    patient_to_variant_to_phase = collections.defaultdict(dict)
    # Read in VCF for families and extract variant copy number infomation
    # Get patient phasing information for each variant
    for family in tqdm(all_families):
        # Find correct family vcf file and process it
        family_vcf = find_input_vcf(vcf_dir, family)
        sample = family_to_sample[family]
        sample_phased_vcf = find_input_vcf(vcf_dir, f"{sample}.phased")
        read_vcf(
            family_vcf,
            sample,
            sample_phased_vcf,
            sample_to_father[sample],
            sample_to_mother[sample],
            gnomad_blacklist,
            pathogenic_variant_to_annotation,
            df_dict,
            df_dict_pathogenic_variants,
            patient_to_variant_to_phase
        )

    print("Writing to output files...")

    # Convert df_dict to pandas dataframe
    out_df = pd.DataFrame.from_dict(df_dict)

    # Make a new column that stores the phase of a patient's variants
    phase_col = list()
    for index, row in out_df.iterrows():
        patient = row['Sample']
        variant = row['Variant']

        if patient in patient_to_variant_to_phase:
            if variant in patient_to_variant_to_phase[patient]:
                phase_col.append(patient_to_variant_to_phase[patient][variant])
            else:
                phase_col.append(None)
        else:
            phase_col.append(None)
    out_df['Phase'] = phase_col

    # Write results to output file
    out_df.to_csv(outfile, sep='\t', index=False)

    # Convert df_dict to pandas dataframe
    out_df = pd.DataFrame.from_dict(df_dict_pathogenic_variants)

    # Make a new column that stores the phase of a patient's variants
    phase_col = list()
    for index, row in out_df.iterrows():
        patient = row['Sample']
        variant = row['Variant']

        if patient in patient_to_variant_to_phase:
            if variant in patient_to_variant_to_phase[patient]:
                phase_col.append(patient_to_variant_to_phase[patient][variant])
            else:
                phase_col.append(None)
        else:
            phase_col.append(None)
    out_df['Phase'] = phase_col

    # Write to output file
    out_df.to_csv(outfile_pathogenic_variants, sep='\t', index=False)
    print("Done")


if __name__ == '__main__':
    main()
