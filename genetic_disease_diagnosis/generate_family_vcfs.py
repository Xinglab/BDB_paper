'''
Author: David Wu (Xing Lab)
Date: 2024.08.07

This is a script designed to split a vcf containing all sample and their parents into either single, duo, or trio VCFs with each VCF
containing information on one sample and their parents (if available). The name of each output vcf will be the value found in the "family_id"
column of the input PED file
'''


# Load required packages
import argparse
import pandas as pd
import subprocess
import sys


def main():
    message = """Splits a vcf containing all samples and their parents into individual family vcfs containing each sample and their parents, if applicable.
                 Please make sure that you have bcftools installed."""
    parser = argparse.ArgumentParser(description=message)

    # Add arguments to parser
    parser.add_argument('-v', metavar='/path/to/population/vcf', required=True,
        help='Input VCF file containing information on all samples and their parents')
    parser.add_argument('-p', metavar='/path/to/gene/coordinate/BED', required=True,
        help='Path to input PED file')
    parser.add_argument('-g', metavar='/path/to/genome/fasta', required=True,
        help='Genome fasta file')
    parser.add_argument('-d', metavar='/path/to/output/directory', required=True,
        help='Path to output directory to write output VCF files to')

    # Parse command-line arguments
    args = parser.parse_args()
    input_vcf, input_ped, genome_fasta, output_dir = args.v, args.p, args.g, args.d

    # Read in PED file
    ped_df = pd.read_csv(input_ped, sep='\t')

    # For each family in PED file, run a bcftools subset command
    for index, row in ped_df.iterrows():
        # Parse out relevant information
        family_id = row['family_id']
        individual_id = row['individual_id']
        father_id = row['paternal_id']
        mother_id = row['maternal_id']

        # samples_to_take stores the list of samples to subset to
        samples_to_take = [str(individual_id)]

        # Checks if father exists. If so, adds it to samples_to_take
        if father_id != -9:
            samples_to_take.append(str(father_id))

        # Checks if mother exists. If so, adds it to samples_to_take
        if mother_id != -9:
            samples_to_take.append(str(mother_id))

        # Run BCFtools command to subset
        bcftools_cmd = f'bcftools view -O u -a -s {",".join(samples_to_take)} {input_vcf} | bcftools view -O u -c 1 | bcftools norm -m -any --multi-overlaps . --fasta-ref {genome_fasta} -c e -o {output_dir}/{family_id}.vcf.gz'
        print(f"Running cmd: {bcftools_cmd}", file=sys.stderr)
        subprocess.run(bcftools_cmd, shell=True, check=True)

if __name__ == '__main__':
    main()
