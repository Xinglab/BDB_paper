'''
Author: David Wu (Xing Lab)
Date: 2024.08.07

This is a script designed to run AMELIE on a set of specified genes for a particular sample with known HPO phenotypes.
The output of this script is a tsv file with the AMELIE score of each gene, and it its sorted so the most likely genes 
causing the patient's phenotypes are listed first.
'''


# Load required packages
import argparse
import collections
import json
import os
import pandas as pd
import requests
import urllib3
from tqdm import *


# Disable InsecureRequestWarning warnings
urllib3.disable_warnings(urllib3.exceptions.InsecureRequestWarning)

# URL to AMELIE API
url = 'https://amelie.stanford.edu/api/gene_list_api/'


# Run AMELIE on a chunk of the genes
def create_patient(patient_genes, patient, patient_phenotypes):
    # Query the AMELIE API
    response = requests.post(
        url,
        verify=False,
        data={
            'patientName': f'{patient}',
            'phenotypes': ','.join(patient_phenotypes),
            'genes': ','.join(patient_genes)
        }
    )
    return response


"""Yield successive n-sized chunks from lst"""
def chunks(lst, n):
    for i in range(0, len(lst), n):
        yield lst[i:i + n]


def main():
    message = """Runs AMELIE on a sample with a given gene list and sample to phenotype mapping"""
    parser = argparse.ArgumentParser(description=message)

    # Add arguments to parser
    parser.add_argument('-i', required=True, help='Patient to run AMELIE on. Must be the same as the "patient_ID" column in your phenotypes file')
    parser.add_argument('-g', metavar='/path/to/ensembl/gene/list', required=True,
        help='''Path to a file containing Ensembl gene IDs for all genes you wish to consider for this AMELIE analysis. The expected file format is one 
                gene ID per line.''')
    parser.add_argument('-p', metavar='/path/to/phenotypes/tsv', required=True,
        help='''Path to tsv file containing mappings between patients to phenotypes. There should be at least two columns, "patient_ID" containing 
                patient IDs and "hpo_code" containing HPO codes. Each row should contain one patient to one HPO code mapping.''')
    parser.add_argument('-o', metavar='/path/to/output/tsv', required=True,
        help='Path to write the output AMELIE gene ranking tsv file')

    # Parse command-line arguments
    args = parser.parse_args()
    patient, gene_list, hpo_phenotypes, outfile = args.i, args.g, args.p, args.o

    # Make sure that the output files provided can be written to
    try:
        output = open(outfile, 'w+')
        output.close()
        os.remove(outfile)
    except:
        raise Exception("The output file %s cannot be written to." % outfile)

    # Read in ensembl gene list
    print("Reading in ensembl gene list...")
    all_ensembl_genes = list()
    with open(gene_list) as f:
        for line in f:
            all_ensembl_genes.append(line.strip())

    # Read in patient to phenotype mapping file
    print("Reading in phenotypes file...")
    patient_phenotypes_df = pd.read_csv(hpo_phenotypes, sep='\t')
    patient_phenotypes_df['patient_ID'] = patient_phenotypes_df['patient_ID'].astype(str)
    patient_phenotypes = set()
    for index, row in patient_phenotypes_df.iterrows():
        if row['patient_ID'] == patient:
            phenotype = row['hpo_code']
            patient_phenotypes.add(phenotype)

    # Throw error if patient has no associated phenotypes
    if len(patient_phenotypes) == 0:
        raise Exception(f'Patient {patient} does not have any associated phenotypes in {hpo_phenotypes}')

    # Number of retries we have until this script exits with an error
    RETRY_LIMIT = 10

    print("Running AMELIE...")
    # This dict will store the scores of each gene
    gene_to_score = collections.defaultdict(list)
    # Run AMELIE in chunks of 1000 genes as to not overload the API
    for chunk in tqdm(list(chunks(all_ensembl_genes, 1000))):
        # Tracker variable to store the status code of the most recent API call
        status_code = None

        # Tracker to keep track of number of tries we have made
        retry_counter = 0

        # Keep trying to ping API until a successful request is made
        while status_code != 200:
            # If status code is not none, this means that status code was not normal on a previous try
            if status_code is not None:
                retry_counter += 1

            # Exit if too many failed API calls
            if retry_counter == RETRY_LIMIT:
                raise Exception(f"AMELIE API call failed after {RETRY_LIMIT} tries, please rerun this script at a later time")   
            
            # Try calling the AMELIE API
            response = create_patient(chunk, patient, patient_phenotypes)
            status_code = response.status_code

        # Process result
        response_json = response.json()
        for gene in response_json:
            gene_id = gene[0]
            scores = gene[1]
            for score_element in scores:
                score = score_element[1]
                gene_to_score[gene_id].append(score)

    # Dict storing the gene to its max AMELIE score
    gene_to_score_final = dict()
    for gene in gene_to_score:
        gene_to_score_final[gene] = max(gene_to_score[gene])

    # Write results to output file
    print("Writing results...")
    output_df = pd.DataFrame(gene_to_score_final.items(), columns=['Gene', 'AMELIE Score'])
    output_df.sort_values(by=['AMELIE Score'], ascending=False, inplace=True)
    output_df['Patient'] = [patient] * output_df.shape[0]
    output_df.to_csv(outfile, sep='\t', index=False)
    print('Done')


if __name__ == "__main__":
    main()
