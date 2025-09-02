'''
Author: David Wu (Xing Lab)
Date: 2024.08.07

This is a script designed to query the OMIM API for all disease-gene-inheritance associations. 
It will dump the results to a TSV file mapping OMIM disease ID to causative gene and inheritance mode.
'''


# Load required packages
import argparse
import collections
import json
import os
import pandas as pd
import urllib.request
from tqdm import *

# How many omim diseases to process at a time
# Feel free to change this to your liking
CHUNKSIZE = 20

# Only consider diseases with these monogenic inheritance patterns
ACCEPTED_INHERETANCE_PATTERNS = set(
    [
        'Autosomal dominant',
        'Autosomal recessive',
        'X-linked dominant',
        'X-linked recessive',
        'Y-linked',
        'Autosomal dominant; Autosomal recessive',
        'X-linked dominant; X-linked recessive',
        'Pseudoautosomal dominant',
        'Pseudoautosomal recessive',
    ]
)


#Yield successive n-sized chunks from lst
def chunks(lst, n):
    for i in range(0, len(lst), n):
        yield lst[i:i + n]


# Returns whether or not phenotype name starts with ? or is wrapped with {} or [] which indicate 
# that the disease is not monogenic
def braces_brackets_question_marks(phenotype_name):
    if '?' == phenotype_name[0]:
        return True
    elif '{' == phenotype_name[0] and '}' == phenotype_name[-1]:
        return True
    elif '[' == phenotype_name[0] and ']' == phenotype_name[-1]:
        return True
    else:
        return False


def main():
    message = """Queries the OMIM API for all disease-gene-inheritance associations in chunks and dumps each chunk's output to an output directory. OMIM limits the 
                 number of API calls you can make in a day so this script saves each chunk's output and keeps track of the genes it has already processed by making
                 a file in the output directory called 'used_genes.txt'. Therefore, you can repeatedly call this script using the same arguments across time to 
                 get the full omim disease knowledgebase."""
    parser = argparse.ArgumentParser(description=message)

    # Add arguments to parser
    parser.add_argument('-m', metavar='/path/to/mimTitles/file', required=True,
        help='Path to the mimTitles.txt file downloaded from OMIM (see https://www.omim.org/downloads on how to get this file)')
    parser.add_argument('-g', metavar='/path/to/genemap2/file', required=True,
        help='Path to the genemap2.txt file downloaded from OMIM (see https://www.omim.org/downloads on how to get this file)')
    parser.add_argument('-k', metavar='OMIM API key', required=True,
        help='API key provided by OMIM to access the OMIM API')
    parser.add_argument('-o', metavar='/path/to/output/directory', required=True,
        help='Output directory to write results to.')
    
    # Parse command-line arguments
    args = parser.parse_args()
    mimtitles_file, genemap_file, API_KEY, output_dir = args.m, args.g, args.k, args.o

    # Maps omim id to disease name
    omim_id_to_name = dict()

    # Stores all omim ids of diseases of interest
    all_omim_ids_of_interest = set()

    print("Reading in mimTitles file...")
    # Read in mimTitles file
    with open(mimtitles_file) as f:
        for line in f:
            # Skip header lines
            if "#" != line[0]:
                # Extract the lines with the appropriate prefix
                tokens = line.strip().split('\t')
                prefix = tokens[0]
                mim_number = tokens[1]
                name = tokens[2]
                # Only take entries with number sign prefix, representing disease with known molecular basis
                if prefix == "Number Sign":
                    # Populate relevant data structures
                    all_omim_ids_of_interest.add(mim_number)
                    omim_id_to_name[mim_number] = name

    # Dict mapping OMIM gene IDs to ensembl gene IDs
    gene_mim_number_to_ensembl_id = dict()

    print("Reading in genemap2 file...")
    # Read in genemap2 file
    with open(genemap_file) as f:
        for line in f:
            # Skip header lines
            if "#" != line[0]:
                # Extract gene to ensembl id mapping
                tokens = line.strip('\n').split('\t')
                gene_mim_number = tokens[5]
                ensembl_id = tokens[10]
                
                # Consider gene only if ensembl id is defined
                if ensembl_id != '':
                    assert gene_mim_number not in gene_mim_number_to_ensembl_id
                    gene_mim_number_to_ensembl_id[gene_mim_number] = ensembl_id

    # Query the OMIM API for all omim ids of interest
    all_omim_ids_of_interest = list(all_omim_ids_of_interest)

    # Base API call that gets the geneMap info
    BASE_API_CALL = 'https://api.omim.org/api/entry?mimNumber={}&include=geneMap&apiKey={}&format=json'
    
    # List to store merged JSON output
    all_json_data = list()

    # Read and store omim ids that you have already used
    used_omim_ids = set()
    if os.path.isfile(f'{output_dir}/used_genes.txt'):
        with open(f'{output_dir}/used_genes.txt') as f:
            for line in f:
                used_omim_ids.add(line.strip())
                
    # Get list of omim ids you need information for
    all_omim_ids_of_interest = [element for element in all_omim_ids_of_interest if element not in used_omim_ids]

    # Store results to output
    output_df_dict = collections.defaultdict(list)

    # Counter to make unique output filename for each chunk
    counter = 0

    # Process all omim ids, in sets of CHUNKSIZE number of omim ids at a time
    print("Calling OMIM API...")
    for chunk in tqdm(list(chunks(all_omim_ids_of_interest, CHUNKSIZE))):
        # Add the relavent mim numbers to the API call string
        mims = ','.join(chunk)

        try:
            api_call = BASE_API_CALL.format(mims, API_KEY)

            # Call the API and get the output in json format
            contents = urllib.request.urlopen(api_call).read()
            json_data = json.loads(contents)
            
            # Make sure we are not overwriting a file that already exists
            output_file = f'{output_dir}/{counter}.json'
            while os.path.isfile(output_file):
                counter += 1
                output_file = f'{output_dir}/{counter}.json'

            # Dump API call output to the output file
            with open(output_file, 'w') as f:
                json.dump(json_data, f)

            # Write to used genes the genes we just got API info for as to not call them again
            used_genes_file = open(f'{output_dir}/used_genes.txt', 'a')
            for mim in chunk:
                used_genes_file.write(f"{mim}\n")
            used_genes_file.close()

            # Increment counter
            counter += 1
        except:
            print("API call failed, your API token probably has exceeded its limit. Please try again later")
            exit(1)


if __name__ == '__main__':
    main()
