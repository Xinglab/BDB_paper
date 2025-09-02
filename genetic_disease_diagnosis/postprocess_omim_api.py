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
from tqdm import *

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
    message = """Collates results from """
    parser = argparse.ArgumentParser(description=message)

    # Add arguments to parser
    parser.add_argument('-in_dir', metavar='/path/to/input/directory', required=True,
        help='Directory get_monogenic_disease_db.py results were written to')
    parser.add_argument('-m', metavar='/path/to/mimTitles/file', required=True,
        help='Path to the mimTitles.txt file downloaded from OMIM (see https://www.omim.org/downloads on how to get this file)')
    parser.add_argument('-g', metavar='/path/to/genemap2/file', required=True,
        help='Path to the genemap2.txt file downloaded from OMIM (see https://www.omim.org/downloads on how to get this file)')
    parser.add_argument('-o', metavar='/path/to/output/file', required=True,
        help='File to write the output to')

    # Parse command-line arguments
    args = parser.parse_args()
    input_dir, mimtitles_file, genemap_file, outfile = args.in_dir, args.m, args.g, args.o

    # Make sure that the output file provided can be written to
    try:
        output = open(outfile, 'w+')
        output.close()
        os.remove(outfile)
    except:
        raise Exception("The output file %s cannot be written to." % outfile)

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

    # Get all output jsons
    jsons = [element for element in os.listdir(input_dir) if element.endswith('.json')]

    # Store results to output
    output_df_dict = collections.defaultdict(list)
    for json_file in tqdm(jsons):
        json_data = json.load(open(f"{input_dir}/{json_file}"))

        # Parse output JSON to get each omim disease to gene to phenotype mapping
        final_data_dict = json_data["omim"]["entryList"]
        
        # Iterate over all entries in the output json
        for entry in final_data_dict:
            # Subsetting result dictionary to relevant sections
            master_dict = entry['entry']

            # Only using live (active) entries
            if master_dict['status'] == 'live':
                # Further extracting relevant information
                omim_id = master_dict['mimNumber']

                # Only consider entries with 'phenotypeMapList' key because this entry contains monogenic disease info
                if 'phenotypeMapList' in master_dict:
                    phenotype_map_list = master_dict['phenotypeMapList']

                    # Iterate over all phenotypes this gene maps to
                    for phenotype_map_entry in phenotype_map_list:
                        phenotype_map = phenotype_map_entry['phenotypeMap']

                        # Disease must have an inheritance pattern
                        if 'phenotypeInheritance' not in phenotype_map:
                            continue

                        # Get relevant info about disease
                        phenotype_name = phenotype_map['phenotype']
                        gene_mim_number = str(phenotype_map['mimNumber'])
                        phenotype_mim_number = phenotype_map['phenotypeMimNumber']
                        phenotype_inheretance = phenotype_map['phenotypeInheritance']
                        phenotype_mapping_key = phenotype_map['phenotypeMappingKey']
                        omim_name = omim_id_to_name[str(omim_id)]

                        # Only consider entry if its gene mim number has an ensembl ID
                        if gene_mim_number in gene_mim_number_to_ensembl_id:
                            # Filter diseases to those that we want
                            if phenotype_mim_number != omim_id:
                                raise Exception('OMIM IDs mismatch')
                            if braces_brackets_question_marks(phenotype_name):
                                continue
                            if phenotype_inheretance not in ACCEPTED_INHERETANCE_PATTERNS:
                                continue
                            if phenotype_mapping_key != 3:
                                continue
                            if "susceptibility" in omim_name.lower():
                                continue

                            # Split the phenotype inheritance in case it is more than one
                            for phenotype_inheretance_single in phenotype_inheretance.split('; '):
                                output_df_dict['OMIM Disease ID'].append(phenotype_mim_number)
                                output_df_dict['OMIM Disease Name'].append(phenotype_name)
                                output_df_dict['OMIM Gene ID'].append(gene_mim_number)
                                output_df_dict['Ensembl Gene ID'].append(gene_mim_number_to_ensembl_id[gene_mim_number])
                                output_df_dict['Inheritance'].append(phenotype_inheretance_single)

    # Write to output file
    print("Writing to output...")
    output_df = pd.DataFrame.from_dict(output_df_dict)
    output_df.to_csv(outfile, sep='\t', index=False)
    print("Done")


if __name__ == '__main__':
    main()
