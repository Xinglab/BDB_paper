'''
Author: David Wu (Xing Lab)
Date: 2024.08.07

Runs transcript structure QTL analysis on CD2AP, CDK10, and TLR1
'''


# Load required packages
import argparse
import collections
import math
import numpy as np
import pandas as pd
import statistics
import statsmodels.api as sm
from tqdm import *


# Ensure that the inputs provided are nonnegative integers
def check_group_size(value):
    ivalue = int(value)
    if ivalue < 1:
        raise argparse.ArgumentTypeError("This argument must be a positive integer value.")
    return ivalue


# Ensure that the inputs provided are positive floats between 0 and 1
def check_0_to_1_input(numeric_type):
    def test_0_to_1_input(value):
        try:
            number = numeric_type(value)
        except:
            raise argparse.ArgumentTypeError(f"This argument must be a positive number.")

        if number < 0 or number > 1:
            raise argparse.ArgumentTypeError(f"This argument must be a positive number between 0 and 1, inclusive.")
        return number
    return test_0_to_1_input


def normalize_data(data):
    """
    Normalize a dataset to have mean 0 and variance of 1.

    Parameters:
    data (array-like): Input dataset

    Returns:
    numpy.ndarray: Normalized dataset with variance of 1
    """
    # Convert to numpy array if not already
    data_array = np.array(data)

    # Calculate current variance
    current_variance = np.var(data_array)

    # If variance is 0 or close to 0, we cannot normalize
    if np.isclose(current_variance, 0):
        raise ValueError("Cannot normalize dataset with zero variance")

    # Calculate scaling factor
    scaling_factor = np.sqrt(1/current_variance)

    # Center the data by subtracting mean
    centered_data = data_array - np.mean(data_array)

    # Scale the centered data to have variance of 1
    normalized_data = centered_data * scaling_factor

    return normalized_data


# Function to extract the metadata from the string representing the metadata from a single file,
def get_metatadata(metadata_string):
    # Dictionary to store metadata key to value mappings
    metadata_dict = dict()

    # Split the metadata strings into discrete key value pairs
    metadata_entries = metadata_string.split(';')

    # Iterate over all key value pairs and parse them and add them to metadata_dict
    for metadata_entry in metadata_entries:
        if metadata_entry != '':
            metadata_entry = metadata_entry.lstrip()
            key_value_pair = metadata_entry.split(' ')
            key = key_value_pair[0]
            value = key_value_pair[1].replace('"', '')
            metadata_dict[key] = value

    return metadata_dict


# Given chrom, start, end coordinates, get all mutations within WINDOW of that
def get_mutations(chrom, left_mutation_coordinate, right_mutation_coordinate, window_size, all_mutations):
    # Get all mutations on the chromosome
    chrom_mutations = [element for element in all_mutations if element.startswith(chrom)]

    # Get all mutations within the window
    to_use_mutations = list()
    for mutation in chrom_mutations:
        mutation_pos = int(mutation.split(':')[1])
        if min(abs(mutation_pos - left_mutation_coordinate), abs(mutation_pos - right_mutation_coordinate)) <= window_size:
            to_use_mutations.append(mutation)

    return to_use_mutations


# Run QTL analysis
def run_QTL(usage_proportion_series, mutation_df, to_use_mutations, pc_covariates, sex_covariates, MIN_GROUP_SIZE, MIN_TOTAL_ALLELE_COUNT):
    results = list()
    chrom_mutation_df = mutation_df.loc[to_use_mutations]
    for mutation in tqdm(to_use_mutations):
        # Get mutation data
        mutation_series = mutation_df.loc[mutation].dropna()

        # Get samples that are shared between proportion_df_ and mutation data
        common_individuals = list(set(mutation_series.index) & set(usage_proportion_series.index))

        # Subset mutation data to the common individuals
        mutation_series = mutation_series.loc[common_individuals]

        # Get the counts of 0/0, 0/1, and 1/1 individuals
        dosage_list = mutation_series.tolist()
        hom_ref_count = dosage_list.count(0)
        het_count = dosage_list.count(1)
        hom_alt_count = dosage_list.count(2)

        # Remove 0/0 individuals if there is and nonzero number of them but there is less than MIN_GROUP_SIZE of them
        if hom_ref_count != 0 and hom_ref_count < MIN_GROUP_SIZE:
            mutation_series = mutation_series[mutation_series != 0]

        # Remove 0/1 individuals if there is and nonzero number of them but there is less than MIN_GROUP_SIZE of them
        if het_count != 0 and het_count < MIN_GROUP_SIZE:
            mutation_series = mutation_series[mutation_series != 1]

        # Remove 1/1 individuals if there is and nonzero number of them but there is less than MIN_GROUP_SIZE of them
        if hom_alt_count != 0 and hom_alt_count < MIN_GROUP_SIZE:
            mutation_series = mutation_series[mutation_series != 2]

        # List of individuals to use for the analysis
        individuals_to_use = mutation_series.index.tolist()

        # Subset proportion usage series to individuals with mutation data
        proportion_series = usage_proportion_series[individuals_to_use]

        # Get the counts of 0/0, 0/1, and 1/1 individuals again
        dosage_list = mutation_series.tolist()
        hom_ref_count = dosage_list.count(0)
        het_count = dosage_list.count(1)
        hom_alt_count = dosage_list.count(2)

        # Filter for MIN_GROUP_SIZE requirement
        if (
            (hom_ref_count >= MIN_GROUP_SIZE and het_count >= MIN_GROUP_SIZE) or
            (hom_ref_count >= MIN_GROUP_SIZE and hom_alt_count >= MIN_GROUP_SIZE) or
            (het_count >= MIN_GROUP_SIZE and hom_alt_count >= MIN_GROUP_SIZE)
        ):
            # Get usage data
            usage_list = proportion_series.tolist()

            # Get the total number of alleles in the population, which is simply 2 * the number of patients
            num_total_alleles = len(individuals_to_use) * 2

            # Get the total number of reference and alternative alleles for the population
            num_alt_alleles = mutation_series.sum()
            num_ref_alleles = num_total_alleles - num_alt_alleles

            # MAF filter for both the ref and alt alleles
            if num_alt_alleles >= MIN_TOTAL_ALLELE_COUNT and num_ref_alleles >= MIN_TOTAL_ALLELE_COUNT:
                dosage = mutation_series.rename('Variant')

                # Get covariates
                pc_covariates_ = pc_covariates.loc[individuals_to_use]
                sex_covariates_ = sex_covariates.loc[individuals_to_use]

                # Make predictors matrix
                predictors = pd.concat([dosage, pc_covariates_, sex_covariates_], axis=1)
                x = sm.add_constant(predictors)

                # Normalize SJ Usage
                usage_list_normalized = list(normalize_data(usage_list))
                y = usage_list_normalized
                normalized_lr = sm.OLS(y, x).fit()

                # Run OLS on unnormalized transcript structure usage data
                y = usage_list
                unnormalized_lr = sm.OLS(y, x).fit()

                if len(unnormalized_lr.params) > 1 and not math.isnan(unnormalized_lr.pvalues['Variant']):
                    # Add result fo the results list
                        results.append({
                             'Variant': mutation,
                             '# Homozygous Ref': hom_ref_count,
                             '# Heterozygous': het_count,
                             '# Homozygous Alt': hom_alt_count,
                             'Normalized Coefficient': normalized_lr.params['Variant'],
                             'Normalized Coefficient SE': normalized_lr.bse['Variant'],
                             'Unnormalized Coefficient': unnormalized_lr.params['Variant'],
                             'Unnormalized Coefficient SE': unnormalized_lr.bse['Variant'],
                             'P Value': unnormalized_lr.pvalues['Variant']
                        })

    # Convert results to a dataframe for easier manipulation
    results_proportion_df = pd.DataFrame(results)
    results_proportion_df.sort_values('P Value', inplace=True)
    return results_proportion_df


def main():
    message = """Runs transcript structure QTL analysis on CD2AP, CDK10, and TLR1"""
    parser = argparse.ArgumentParser(description=message)

    parser.add_argument('-quant', metavar='/path/to/ESPRESSO/quantification/file', required=True,
        help='Path to file containing transcript quantifications output by ESPRESSO')
    parser.add_argument('-gtf', metavar='/path/to/ESPRESSO/GTF/file', required=True,
        help='Path to GTF file output by ESPRESSO')
    parser.add_argument('-m', metavar='/path/to/mutations/file', required=True,
        help='Path to file generated by get_variant_matrix_QTL.py')
    parser.add_argument('-pcs', metavar='/path/to/plink2/pca/file', required=True,
        help='File with top genetic PCs generated by plink2 to use a covariates')
    parser.add_argument('-ped', metavar='/path/to/ped/file', required=True,
        help='PED file with sex of individuals to use as a covariate')
    parser.add_argument('-o', metavar='/path/to/output/file', required=True,
        help='Path to the output file')
    parser.add_argument('--min_minor_allele_frequency', metavar='MIN_MAF', default=0.05, type=check_0_to_1_input(float),
        help='Minimum minor allele frequency to use for sjQTL testing (default: 0.05)')
    parser.add_argument('--min_group_size', metavar='MIN_GROUP_SIZE', default=2, type=check_group_size,
        help='Minimum number of samples (apart from 0) in the 0/0, 0/1, and 1/1 groups for a variant (default: 2)')
    parser.add_argument('--window_size', metavar='WINDOW_SIZE', default=200000, type=check_group_size,
        help='Mutation window size (default: 200kb)')

    # Parse command-line arguments
    args = parser.parse_args()

    #espresso_esp_file = '/scr1/users/wud3/BDB/BDB_FINAL/reference/espresso_fixed/espresso_final/samples_N2_R0_abundance.esp'
    #espresso_gtf_file = '/scr1/users/wud3/BDB/BDB_FINAL/reference/espresso_fixed/espresso_final/samples_N2_R0_updated.gtf'
    espresso_esp_file = args.quant
    espresso_gtf_file = args.gtf
    mutation_file = args.m
    pcs_file = args.pcs
    ped_file = args.ped
    outfile = args.o

    MIN_MAF = args.min_minor_allele_frequency
    MIN_GROUP_SIZE = args.min_group_size
    WINDOW_SIZE = args.window_size

    # Print out parameters
    print(f"Minimum minor allele frequency: {MIN_MAF}")
    print(f"Minimum group size: {MIN_GROUP_SIZE}")
    print(f"Window size: {WINDOW_SIZE}")

    print("Processing ESPRESSO isoform quantification file...")
    # Read in ESPRESSO isoform quantification file
    # We use this file to generate isoform to gene ID mappings
    expresso_data = pd.read_csv(espresso_esp_file, sep='\t', index_col=0)

    # Subset to only isoforms with an annotated gene ID
    expresso_data = expresso_data.dropna(subset=['gene_ID'])
    all_genes = set(expresso_data['gene_ID'])

    # Get gene to transcript and transcript to gene mappings
    gene_to_transcripts = collections.defaultdict(set)
    transcript_to_gene = dict()
    for row in expresso_data.itertuples(index=True):
        index = row[0]
        genes = row[2]
        for gene in genes.split(','):
            gene = gene.split('.')[0]
            gene_to_transcripts[gene].add(index)
            transcript_to_gene[index] = gene

    # Drop metadata columns so that dataframe only includes counts data
    expresso_data.drop(columns=["transcript_name", "gene_ID"], inplace=True)

    print("Processing ESPRESSO GTF file...")
    # Read in the ESPRESSO GTF file to get the transcript to its exons
    transcript_to_exons = collections.defaultdict(set)
    with open(espresso_gtf_file) as f:
        for line in f:
            # Skip header lines
            if line[0] != '#':
                # Parse out metadata and transcript the line represents
                tokens = line.strip().split('\t')
                metadata_dict = get_metatadata(tokens[8])
                transcript_id = metadata_dict['transcript_id']
                if tokens[2] == 'exon':
                    # If line represents an exon entry, parse out the exon information and add it to transcript_to_exons
                    if transcript_id in transcript_to_gene:
                        chrom = tokens[0]
                        start = int(tokens[3])
                        end = int(tokens[4])
                        exon_number = int(metadata_dict['exon_number'])
                        transcript_to_exons[transcript_id].add((chrom, start, end, exon_number))

    # Postprocess the exon to transcript mapping to generate a dictionary mapping a transcript to a sorted
    # list of its transcript in order. Also get the first and last exons for a transcript
    transcript_to_exons_final = dict()
    transcript_to_first_exon = dict()
    transcript_to_last_exon = dict()
    for transcript in transcript_to_exons:
        # Sort list of exons by exon number to make an ordered list
        transcript_to_exons_final[transcript] = sorted(list(transcript_to_exons[transcript]), key=lambda x : x[-1])

    print("Reading in mutation dosage file...")
    # Read in mutation dosage data
    mutation_df = pd.read_csv(
        mutation_file,
        sep='\t',
        index_col=0
    )

    # Get population size
    population_size = len(mutation_df.columns.tolist())
    print(f"Population size: {population_size}")

    # Initialize MIN_TOTAL_ALLELE_COUNT
    MIN_TOTAL_ALLELE_COUNT = population_size * 2 * MIN_MAF
    print(f"Minimum total allele count: {MIN_TOTAL_ALLELE_COUNT}")

    print("Reading in PCA results file...")
    # Read in PCA results file
    pc_covariates = pd.read_csv(
        pcs_file,
        sep='\t',
        index_col=0
    )
    pc_covariates.index = pc_covariates.index.astype(str)

    print("Reading in PED file...")
    # Read in PED file
    sex_covariates = pd.read_csv(ped_file, sep='\t', usecols=['individual_id', 'sex'], index_col=0)
    sex_covariates.index = sex_covariates.index.astype(str)
    sex_covariates = sex_covariates['sex'].rename('Sex')
    sex_covariates = sex_covariates.replace(1, 0).replace(2, 1)

    # Get list of all variants in mutation_df
    all_mutations = mutation_df.index.tolist()

    # Stores all QTL results
    results_df_list = list()

    # CD2AP
    gene = 'ENSG00000198087'
    chrom = 'chr6'
    exon_of_interest = (47504677, 47504758)
    left_mutation_coordinate = 47504677
    right_mutation_coordinate = 47504758

    transcripts_of_interest = set()
    all_transcripts_to_use = set()
    all_gene_transcripts = gene_to_transcripts[gene]
    for transcript in all_gene_transcripts:
        transcript_exons = transcript_to_exons[transcript]
        transcript_exons = set([(exon[1], exon[2]) for exon in transcript_exons])
        transcript_start = min([exon[0] for exon in transcript_exons])
        transcript_end = max([exon[1] for exon in transcript_exons])
        if transcript_start <= left_mutation_coordinate and transcript_end >= right_mutation_coordinate:
            all_transcripts_to_use.add(transcript)
            if exon_of_interest in transcript_exons:
                transcripts_of_interest.add(transcript)

    gene_df = expresso_data.loc[list(all_transcripts_to_use)]
    gene_counts_series = gene_df.sum()
    gene_counts_series = gene_counts_series[gene_counts_series >= 20]

    transcript_of_interest_counts_series = gene_df.loc[list(transcripts_of_interest)].sum()
    transcript_of_interest_counts_series = transcript_of_interest_counts_series.loc[gene_counts_series.index.tolist()]

    usage_proportion_series = transcript_of_interest_counts_series / gene_counts_series

    to_use_mutations = get_mutations(chrom, left_mutation_coordinate, right_mutation_coordinate, WINDOW_SIZE, all_mutations)
    results_proportion_df = run_QTL(usage_proportion_series, mutation_df, to_use_mutations, pc_covariates, sex_covariates, MIN_GROUP_SIZE, MIN_TOTAL_ALLELE_COUNT)
    results_proportion_df['Gene'] = ['CD2AP'] * results_proportion_df.shape[0]
    results_df_list.append(results_proportion_df)

    samples_to_use = usage_proportion_series.index.tolist()
    mutation_dosage_df = mutation_df.loc[to_use_mutations][samples_to_use].T
    assert usage_proportion_series.index.tolist() == mutation_dosage_df.index.tolist()
    mutation_dosage_df.insert(0, "Exon Usage", usage_proportion_series.values.tolist())
    mutation_dosage_df.to_csv('CD2AP_exon_qtl_histogram_data.csv')

    # CDK10
    gene = 'ENSG00000185324'
    chrom = 'chr16'
    exon_of_interest = (89694173, 89695070)
    left_mutation_coordinate = 89694173
    right_mutation_coordinate = 89695070

    transcripts_of_interest = set()
    all_transcripts_to_use = set()
    all_gene_transcripts = gene_to_transcripts[gene]
    for transcript in all_gene_transcripts:
        transcript_exons = transcript_to_exons[transcript]
        transcript_exons = set([(exon[1], exon[2]) for exon in transcript_exons])
        transcript_start = min([exon[0] for exon in transcript_exons])
        transcript_end = max([exon[1] for exon in transcript_exons])
        if transcript_start <= left_mutation_coordinate and transcript_end >= right_mutation_coordinate:
            all_transcripts_to_use.add(transcript)
            if exon_of_interest in transcript_exons:
                transcripts_of_interest.add(transcript)

    gene_df = expresso_data.loc[list(all_transcripts_to_use)]
    gene_counts_series = gene_df.sum()
    gene_counts_series = gene_counts_series[gene_counts_series >= 20]

    transcript_of_interest_counts_series = gene_df.loc[list(transcripts_of_interest)].sum()
    transcript_of_interest_counts_series = transcript_of_interest_counts_series.loc[gene_counts_series.index.tolist()]

    usage_proportion_series = transcript_of_interest_counts_series / gene_counts_series

    to_use_mutations = get_mutations(chrom, left_mutation_coordinate, right_mutation_coordinate, WINDOW_SIZE, all_mutations)
    results_proportion_df = run_QTL(usage_proportion_series, mutation_df, to_use_mutations, pc_covariates, sex_covariates, MIN_GROUP_SIZE, MIN_TOTAL_ALLELE_COUNT)
    results_proportion_df['Gene'] = ['CDK10'] * results_proportion_df.shape[0]
    results_df_list.append(results_proportion_df)

    samples_to_use = usage_proportion_series.index.tolist()
    mutation_dosage_df = mutation_df.loc[to_use_mutations][samples_to_use].T
    assert usage_proportion_series.index.tolist() == mutation_dosage_df.index.tolist()
    mutation_dosage_df.insert(0, "Exon Usage", usage_proportion_series.values.tolist())
    mutation_dosage_df.to_csv('CDK10_double_intron_retention_qtl_histogram_data.csv')

    # TLR1
    gene = 'ENSG00000174125'
    chrom = 'chr4'
    exons_of_interest = set([(38800857, 38800948), (38804306, 38804382)])
    left_mutation_coordinate = 38800857
    right_mutation_coordinate = 38804382

    transcripts_of_interest = set()
    all_transcripts_to_use = set()
    all_gene_transcripts = gene_to_transcripts[gene]
    for transcript in all_gene_transcripts:
        transcript_exons = transcript_to_exons[transcript]
        transcript_exons = set([(exon[1], exon[2]) for exon in transcript_exons])
        transcript_start = min([exon[0] for exon in transcript_exons])
        transcript_end = max([exon[1] for exon in transcript_exons])
        if transcript_start <= left_mutation_coordinate and transcript_end >= right_mutation_coordinate:
            all_transcripts_to_use.add(transcript)
            if len(transcript_exons & exons_of_interest) == 0:
                transcripts_of_interest.add(transcript)

    gene_df = expresso_data.loc[list(all_transcripts_to_use)]
    gene_counts_series = gene_df.sum()
    gene_counts_series = gene_counts_series[gene_counts_series >= 20]

    transcript_of_interest_counts_series = gene_df.loc[list(transcripts_of_interest)].sum()
    transcript_of_interest_counts_series = transcript_of_interest_counts_series.loc[gene_counts_series.index.tolist()]

    usage_proportion_series = transcript_of_interest_counts_series / gene_counts_series

    to_use_mutations = get_mutations(chrom, left_mutation_coordinate, right_mutation_coordinate, WINDOW_SIZE, all_mutations)
    results_proportion_df = run_QTL(usage_proportion_series, mutation_df, to_use_mutations, pc_covariates, sex_covariates, MIN_GROUP_SIZE, MIN_TOTAL_ALLELE_COUNT)
    results_proportion_df['Gene'] = ['TLR1'] * results_proportion_df.shape[0]
    results_df_list.append(results_proportion_df)

    final_df = pd.concat(results_df_list)
    final_df.to_csv(outfile, sep='\t', index=False)

    samples_to_use = usage_proportion_series.index.tolist()
    mutation_dosage_df = mutation_df.loc[to_use_mutations][samples_to_use].T
    assert usage_proportion_series.index.tolist() == mutation_dosage_df.index.tolist()
    mutation_dosage_df.insert(0, "Exon Usage", usage_proportion_series.values.tolist())
    mutation_dosage_df.to_csv('TLR1_double_exon_skipping_qtl_histogram_data.csv')

    print("Done")


if __name__ == '__main__':
    main()
