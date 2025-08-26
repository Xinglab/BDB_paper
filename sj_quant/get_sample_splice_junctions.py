'''
Author: David Wu and Robert Wang (Xing Lab)
Date: 2024.08.07

This is a script designed to extract unique splice junctions in a BAM file of long-read RNA sequencing read alignments.
Our script will produce a tab-separated file with the following pieces of information:
    * Chromosome
    * Splice junction start coordinate (1-indexed, fully closed)
    * Splice junction end coordinate (1-indexed, fully closed)
    # Strand of splice junction
'''


# Load required packages
import argparse
import os
import pysam
import re
import numpy as np
from tqdm import *


# These next two lines define the three canonical splice donor/acceptor pairs for 
# the plus and minus strand that will be used to determine the strand of a splice junction
PLUS_STRAND_SPLICING_PAIRS = set([('GT', 'AG'), ('GC', 'AG'), ('AT', 'AC')])
MINUS_STRAND_SPLICING_PAIRS = set([('CT', 'AC'), ('CT', 'GC'), ('GT', 'AT')])

# These next three lines define the characters used to represent the strand of a splice junction/read
PLUS_STRAND = '+'
MINUS_STRAND = '-'
INDETERMINANT_STRAND = '?'


# Extracts coordinates of all splice junctions contained in a CIGAR string
def extractSpliceJunctions(cigar, start, chrom):
    # Parse CIGAR string into blocks of alignment characters
    blocks = re.findall('(\d+)(\D+)', cigar)
    cumlen = np.cumsum([0] + [int(item[0]) if item[1] in {'M', 'D', 'N'} else 0 for item in blocks][:-1])
    blocks = [(cumlen[i]+start, int(blocks[i][0]), blocks[i][1]) for i in range(len(blocks))]

    # Extract splice junction coordinates contained in blocks
    sjIdx = [i for i in range(len(blocks)) if blocks[i][2] == 'N']
    if len(sjIdx) > 0:
        return [(chrom, blocks[idx][0]+1, blocks[idx+1][0]) for idx in sjIdx]
    else:
        return []


# Ensure that the inputs provided are nonnegative
def nonnegative(numeric_type):
    def require_positive(value):
        try:
            number = numeric_type(value)
        except:
            raise argparse.ArgumentTypeError(f"Input {value} must be a nonnegative number.")

        if number < 0:
            raise argparse.ArgumentTypeError(f"Number {value} must be nonnegative.")
        return number
    return require_positive


# Function to infer the strand of a splice junction given its start and end coordinates and 
# a pysam object of the human genome fasta. Tries to infer the strand based on the splice sites
# sequences at each end of the splice juction
def infer_sj_strand(chrom, start, end, fasta):
    # Get the leftmost two bases of the splice junction, representing a splice site
    left_splice_site = fasta.fetch(chrom, start - 1, start + 1)

    # Get the rightmost two bases of the splice junction, representing a splice site
    right_splice_site = fasta.fetch(chrom, end - 2, end)

    # Check to see if we can determine what strand this splice site is, either +, -, or ? (which means indeterminate)
    # using the pair of splice sites they contain
    splice_site_pair = (left_splice_site, right_splice_site)
    if splice_site_pair in PLUS_STRAND_SPLICING_PAIRS:
        return PLUS_STRAND
    elif splice_site_pair in MINUS_STRAND_SPLICING_PAIRS:
        return MINUS_STRAND
    else:
        return INDETERMINANT_STRAND


def main():
    message = """Extracts unique splice junctions for a given file of long-read RNA sequencing read alignments from a single sample"""
    parser = argparse.ArgumentParser(description=message)

    # Add arguments to parser
    parser.add_argument('-i', metavar='/path/to/input/read/alignments/BAM', required=True,
        help='Path to BAM file of input read alignments from your sample')
    parser.add_argument('-m', required=True, type=nonnegative(int), 
        help='Minimum MAPQ score for read alignments')
    parser.add_argument('-f', metavar='/path/to/genome/fasta', required=True,
        help='Path to hg38 fasta (must be indexed)')
    parser.add_argument('-o', metavar='/path/to/output/file', required=True,
        help='Path to output file.')

    # Parse command-line arguments
    args = parser.parse_args()
    bam_file, MIN_MAPQ, fasta_file, outfile = args.d, args.m, args.f, args.o

    # Make sure that the output file provided can be written to
    try:
        output = open(outfile, 'w+')
        output.close()
        os.remove(outfile)
    except:
        raise Exception("The output file %s cannot be written to." % outfile)

    # Read in each BAM file
    print("Processing BAM files...")
    samfile = pysam.AlignmentFile(f"{bam_file}", 'rb')

    # Load the hg38 FASTA file with its index
    fasta = pysam.FastaFile(fasta_file)

    # Set to store all splice junctions found
    splice_junctions = set()

    # Iterate over all alignments in samfile
    for read in tqdm(samfile.fetch(), total=samfile.count()):
        # Ignore secondary and supplementary alignments and enforce MAPQ filter
        if not read.is_secondary and not read.is_supplementary and read.mapping_quality >= MIN_MAPQ:
            # Get chrom of read
            chrom = read.reference_name

            # List that will contain the inferred strand of all splice junctions in this read
            sj_strands = set()

            # Pull out splice junctions contained in the read
            sjList = extractSpliceJunctions(read.cigarstring, read.reference_start, chrom)
            
            # Update sj2Gene and sj2Count with splice junctions
            for sj in sjList:
                # Get the start and end coordinates of the splice junction
                start = sj[1]
                end = sj[2]

                # If strand can be successfully inferred, add it to sj_strands
                strand = infer_sj_strand(chrom, start, end, fasta)
                if strand != INDETERMINANT_STRAND:
                    sj_strands.add(strand)

            # If read has only one possible strand, we can use it in our downstream analysis
            if len(sj_strands) == 1:
                # Get the strand of the read
                read_strand = sj_strands.pop()

                # Add information of all splice junctions in the read to splice_junctions
                for sj in sjList:
                    start = sj[1]
                    end = sj[2]
                    
                    splice_junctions.add((chrom, str(start), str(end), read_strand))

    print("Writing results to output file...")
    # Write all splice junctions discovered to output file
    output = open(outfile, 'w+')
    # Write header line
    output.write("Chrom\tStart\tEnd\tStrand\n")
    for splice_junction in tqdm(splice_junctions):
        output.write('\t'.join(splice_junction) + "\n")
    output.close()
    print('Done')


if __name__ == '__main__':
    main()
