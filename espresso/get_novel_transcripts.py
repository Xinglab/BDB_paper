'''
Author: David Wu (Xing Lab)
Date: 2025.07.15

This is a script designed to take in a GTF containing ESPRESSO quantified transcripts, and filter the transcripts to those that are novel.
Novel transcripts are defined to not be in the gencode annotation and discovered by ESPRESSO. The purpose of this script is to 
prepare a file that will be used as input to the SQUANTI3 filtering pipeline to remove novel transcripts that are likely due to ESPRESSO
artifacts.

Our script will produce 1 output:

(1) A GTF file containing only transcripts that were novel (ie discovered by ESPRESSO and not in the reference GENCODE annotation)
'''

# Load required packages
import argparse


# Function to extract metadata from GTF file lines
def get_metatadata(metadata_string):
    # Dictionary to store final parsed attributes
    metadata_dict = dict()

    # Split the attribute string into tokens representing individual attribute strings
    metadata_entries = metadata_string.split(';')

    # Process each individual attribute string to extract the key value pair representing the
    # specific attribute and its value
    for metadata_entry in metadata_entries:
        if metadata_entry != '':
            metadata_entry = metadata_entry.lstrip()
            key_value_pair = metadata_entry.split(' ')
            key = key_value_pair[0]
            value = key_value_pair[1].replace('"', '')
            metadata_dict[key] = value

    return metadata_dict


def main():
    message = """Produces a GTF file containing only novel transcripts discoverd by ESPRESSO for SQUANTI3 filtering"""
    parser = argparse.ArgumentParser(description=message)

    # Add arguments to parser
    parser.add_argument('-i', metavar='/path/to/ESPRESSO/GTF/file', required=True,
        help='Path to the GTF file output by your first ESPRESSO run')
    parser.add_argument('-o', metavar='/path/to/output/tsv', required=True,
        help='Path to output GTF containing only ESPRESSO discovered novel transcripts')

    # Parse command-line arguments
    args = parser.parse_args()
    input_gtf, output_gtf = args.i, args.o

    out_gtf = open(output_gtf, 'w+')
    with open(input_gtf) as f:
        for line in f:
            if line[0] != '#':
                tokens = line.strip().split('\t')
                metadata_dict = get_metatadata(tokens[8])
                gene = metadata_dict['gene_id']
                if gene != 'NA':
                    transcript_id = metadata_dict['transcript_id']
                    if transcript_id.startswith("ESPRESSO:"):
                        out_gtf.write(line)
            else:
                out_gtf.write(line)
    out_gtf.close()

if __name__ == "__main__":
    main()
    