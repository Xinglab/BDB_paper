'''
Author: David Wu (Xing Lab)
Date: 2024.08.07

Given the sjQTL results and GWAS catalog data, generates four file outputs

Output files:

1. A tsv file mapping EFO IDs to the English disease terms that the EFO ID represents

2. A tsv file that maps a GWAS study ID to its set of significant variants

3. A tsv file that maps a GWAS study ID to the disease it is about

4. A tsv file that maps a summary statistics ID to the GWAS study it the summary statistics
   ID represents
'''

# Load required packages
import argparse
import collections
import os
import pandas as pd
import yaml
from tqdm import *


def main():
    message = """Generates files that will be used in the sjQTL GWAS colocalization pipeline"""
    parser = argparse.ArgumentParser(description=message)

    # Add arguments to parser
    parser.add_argument('--sumstats_dir', metavar='/path/to/input/directory/containing/all/sumstats/tsv/files', required=True,
        help='Path to the directory containing GWAS Catalog summary statistics files, in tsv format')
    parser.add_argument('--sumstats_metadata_dir', metavar='/path/to/input/directory/containing/all/sumstats/metadata/yaml/files', required=True,
        help='Path to the directory containing GWAS Catalog summary statistics metadata files, in yaml format')
    parser.add_argument('--gwas_trait_mappings_file', metavar='/path/to/gwas/catalog/trait/mappings/file', required=True,
        help='Path to the GWAS catalog file containing trait information metadata')
    parser.add_argument('--gwas_catalog_associations_file', metavar='/path/to/gwas/catalog/associations/file', required=True,
        help='Path to the GWAS catalog file containing the variant-disease associations for each GWAS catalog study')
    parser.add_argument('--efo_id_to_term_file', metavar='/path/to/EFO/ID/to/disease/output/file', required=True,
        help='Path to the file to write the EFO ID to disease term mappings to')
    parser.add_argument('--study_to_efo_to_variants_file', metavar='/path/to/study/to/efo/to/variants/output/file', required=True,
        help='Path to the file to write the mapping between GWAS Catalog studies and their significant variants and corresponding EFO IDs')
    parser.add_argument('--sumstats_id_to_gwas_id_file', metavar='/path/to/sumstats/id/to/gwas/id/output/file', required=True,
        help='Path to the file to write the mapping between sumstats IDs and GWAS study IDs')
    parser.add_argument('--efo_to_study_id_file', metavar='/path/to/efo/to/gwas/study/output/file', required=True,
        help='Path to the file to write the mapping between EFO IDs and GWAS Catalog study IDs')
 
    # Parse command-line arguments
    args = parser.parse_args()

    tsv_dir = args.sumstats_dir
    yaml_dir = args.sumstats_metadata_dir
    gwas_trait_mappings = args.gwas_trait_mappings_file
    gwas_catalog_associations = args.gwas_catalog_associations_file

    # Output files
    efo_id_to_term_file = args.efo_id_to_term_file
    study_to_efo_to_variants_file = args.study_to_efo_to_variants_file
    sumstats_id_to_gwas_id_file = args.sumstats_id_to_gwas_id_file
    efo_to_study_id_file = args.efo_to_study_id_file

    # Get all summary statistics tsv files
    all_tsv_files = os.listdir(tsv_dir)

    # Get the summary statistics IDs from the summary statistics filenames
    all_tsv_studies = set([element.split('.')[0] for element in all_tsv_files])

    # Get all summary statistics metadata yaml files
    all_yaml_files = os.listdir(yaml_dir)

    # These represent the GWAS Catalog parent EFO terms that represent diseases
    # We are only interested in colocalizing our sjQTLs with GWASes of diseases
    diseases = ['Cancer', 'Immune system disorder', 'Other disease', 'Cardiovascular disease', 'Neurological disorder', 'Metabolic disorder', 'Digestive system disorder']
    
    print('Processing GWAS catalog trait mappings...')

    # Read in gwas trait mappings file
    gwas_trait_mappings_df = pd.read_csv(gwas_trait_mappings, sep='\t')
    
    # Subset to traits representing diseases
    gwas_trait_mappings_df = gwas_trait_mappings_df.loc[gwas_trait_mappings_df['Parent term'].isin(diseases)]
    
    # Drop duplicates mappings
    gwas_trait_mappings_df = gwas_trait_mappings_df.drop_duplicates(subset=['EFO URI', 'EFO term', 'Parent term'])
    
    # This dictionary will store the mappings between EFO IDs and disease names
    efo_uri_to_term = dict()

    # Stores all EFO IDs that represent diseases
    accepted_efo_uris = set()

    # Populate efo_uri_to_term and accepted_efo_uris
    for efo_uri, efo_term in zip(gwas_trait_mappings_df['EFO URI'], gwas_trait_mappings_df['EFO term']):
        efo_uri = efo_uri.split('/')[-1]
        efo_uri_to_term[efo_uri] = efo_term
        accepted_efo_uris.add(efo_uri)

    print('Processing GWAS catalog associations...')

    # Read in GWAS Catalog association files
    gwas_associations_df = pd.read_csv(gwas_catalog_associations, sep='\t')

    # Drop entries where there is insufficient data/metadata to successfully process the entry
    gwas_associations_df = gwas_associations_df.dropna(subset=['MAPPED_TRAIT_URI', 'STUDY ACCESSION', 'CHR_ID', 'CHR_POS'])

    # Make a new column containing the EFO ID of the trait that the association belongs to
    gwas_associations_df['MAPPED_TRAIT_URI'] = [element.split('/')[-1] for element in gwas_associations_df['MAPPED_TRAIT_URI']]
    
    # Subset associations to only those traits we are interested in (ie disease traits)
    gwas_associations_df = gwas_associations_df.loc[gwas_associations_df['MAPPED_TRAIT_URI'].isin(accepted_efo_uris)]

    # Create a list of autosome. We are interested only in variants on autosomes
    accepted_chroms = set([str(i) for i in range(1, 23)])

    # Maps each study to its diseases and significant variants
    study_to_efos_to_significant_variants = collections.defaultdict(lambda : collections.defaultdict(list))

    # Populate study_to_efos_to_significant_variants
    for index, row in tqdm(gwas_associations_df.iterrows(), total=gwas_associations_df.shape[0]):
        # Get the EFO ID of the trait that this association associates
        efo = row['MAPPED_TRAIT_URI']

        # Get the study ID of this association
        study = row['STUDY ACCESSION']

        # Gets the chromosome of the variant in this association
        chrom = row['CHR_ID']
        if isinstance(chrom, float):
            chrom = str(int(chrom))
        assert isinstance(chrom, str)

        # Only process the variant if it is in an autosome
        if chrom in accepted_chroms:
            # Get the position of the variant
            pos = int(float(str(row['CHR_POS'])))
            study_to_efos_to_significant_variants[study][efo].append(f"chr{chrom}:{pos}")

    # Maps summary statistics ID to the study ID 
    sumstats_study_id_to_gwas_study_id = dict()
    
    # Maps an EFO ID to its GWAS Catalog study IDs
    ontology_to_studies = collections.defaultdict(set)
    print("Processing yaml metadata files...")

    # Read all YAML metadata files
    for yaml_file in tqdm(all_yaml_files):
        # Get the summary statistics ID from the file name
        yaml_study = yaml_file.split('.')[0]

        # Only process YAML if we have the tsv summary statistics file for this study
        if yaml_study in all_tsv_studies:
            with open(f"{yaml_dir}/{yaml_file}") as stream:
                try:
                    # Load yaml data
                    yaml_data = yaml.safe_load(stream)
                    
                    # Get GWAS study ID
                    study_id = yaml_data['gwas_id']

                    # Only process further if the GWAS study ID has significant variants
                    # we are interested in
                    if study_id in study_to_efos_to_significant_variants:
                        # Only process YAML data if proper metadata is present
                        if 'ontology_mapping' in yaml_data:
                            # Get EFO IDs associated with this summary statistics file
                            ontologies = yaml_data['ontology_mapping']

                            # Iterate over all EFO terms in ontologies 
                            for efo_uri in ontologies:
                                # Only process this EFO ID if it represents a disease process and the study has signficiant variants for this EFO ID
                                if efo_uri in accepted_efo_uris and efo_uri in study_to_efos_to_significant_variants[study_id]:
                                    # For suriving EFOs, populate ontology_to_studies and sumstats_study_id_to_gwas_study_id
                                    ontology_to_studies[efo_uri].add(yaml_study)
                                    sumstats_study_id_to_gwas_study_id[yaml_study] = study_id
                except yaml.YAMLError as exc:
                    continue

    # Write to output files
    print("Writing to output files...")
    with open(efo_id_to_term_file, 'w+') as f:
        for efo_uri in efo_uri_to_term:
            term = efo_uri_to_term[efo_uri]
            f.write(f"{efo_uri}\t{term}\n")

    with open(study_to_efo_to_variants_file, 'w+') as f:
        for study in study_to_efos_to_significant_variants:
            for efo in study_to_efos_to_significant_variants[study]:
                for variant in study_to_efos_to_significant_variants[study][efo]:
                    f.write(f"{study}\t{efo}\t{variant}\n")
    
    with open(sumstats_id_to_gwas_id_file, 'w+') as f:
        for yaml_id in sumstats_study_id_to_gwas_study_id:
            gwas_id = sumstats_study_id_to_gwas_study_id[yaml_id]
            f.write(f"{yaml_id}\t{gwas_id}\n")
    
    with open(efo_to_study_id_file, 'w+') as f:
        for ontology in ontology_to_studies:
            for study in ontology_to_studies[ontology]:
                f.write(f'{ontology}\t{study}\n')
    print("Done")


if __name__ == '__main__':
    main()
