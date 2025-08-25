library(data.table)
library(dplyr)
library(tidyr)
library(optparse)

################################################################################
# Set up command line argument parsing
################################################################################
option_list <- list(
  make_option(c("-s", "--sqanti"), type="character", default=NULL, 
              help="Path to SQANTI3 filtered classification file", metavar="FILE"),
  make_option(c("-n", "--novel_gtf"), type="character", default=NULL,
              help="Path to unfiltered novel transcript GTF from ESPRESSO Pass 1", metavar="FILE"),
  make_option(c("-g", "--gencode_gtf"), type="character", default=NULL, 
              help="Path to reference GENCODE GTF", metavar="FILE"),
  make_option(c("-o", "--output"), type="character", default=NULL,
              help="Path to output polished GTF file for ESPRESSO pass 2", metavar="FILE")
)

opt_parser <- OptionParser(option_list=option_list)
opt <- parse_args(opt_parser)

# Check if required arguments are provided
if (is.null(opt$sqanti) || is.null(opt$novel_gtf) || is.null(opt$gencode_gtf) || is.null(opt$output)) {
  cat("\nprocessSQANTI3.R: Filter novel transcripts using SQANTI3 quality metrics\n")
  cat("\nDescription:\n")
  cat("  This script takes in the SQANTI3 outputs and filters novel transcripts to those with high confidence \n")
  cat("  Specifically, it applies the following filtering criteria\n")
  cat("  1. within CAGE peak\n")
  cat("  2. has polyA evidence\n")
  cat("  3. has multiple exons\n")
  cat("  After filtering novel transcripts, this script combines them with the GENCODE reference annotation for ESPRESSO Pass 2.\n\n")
  cat("Usage example:\n")
  cat("  Rscript processSQANTI3.R \\\n")
  cat("    --sqanti sqanti_classification.txt \\\n")
  cat("    --novel_gtf novel_transcripts.gtf \\\n")
  cat("    --gencode_gtf gencode.v38.annotation.gtf \\\n")
  cat("    --output polished_annotation_for_pass2.gtf\n\n")
  print_help(opt_parser)
  stop("All input and output files must be specified.", call.=FALSE)
}

################################################################################
# Read SQANTI3 files, filter, and write polished GTF for ESPRESSO pass 2
################################################################################
## Load Files
# Load SQANTI Filtering Information
sqanti <- read.table(opt$sqanti, header = T)

# Load Unfiltered Novel Transcript GTF from ESPRESSO Pass 1
novel_gtf_unfiltered <- read.table(opt$novel_gtf,
                                   sep='\t',
                                   header=F,
                                   quote="")

# Load Reference GENCODE GTF 
gencode_gtf <- read.table(opt$gencode_gtf,
                          sep='\t',
                          header=F,
                          quote="")

################################################################################
# Filter Novel Transcripts from ESPRESSO Pass 1 With SQANTI3 Reports
################################################################################
# Filters are pulled from Gandal Lab Paper
# https://github.com/gandallab/Dev_Brain_IsoSeq/blob/main/code/TALON%20whitelist.ipynb
# Ignoring filters based on number of reads/number of samples, as this will happen at a later stage
sqanti_filtered <- sqanti %>% filter(within_CAGE_peak & (polyA_motif_found | within_polyA_site) & exons > 1)

# Make isoform ID column for unfiltered isoforms from pass 1
novel_gtf_unfiltered$isoform <- gsub('"', '', sub(';.*', '', sub('.*transcript_id ', '', novel_gtf_unfiltered$V9)))

# Filter novel transcript GTF from ESPRESSO first pass according to SQANTI3 metrics
novel_gtf_filtered <- as.data.frame(
  novel_gtf_unfiltered %>% 
    inner_join(sqanti_filtered, by=join_by(isoform)) %>%
    select(paste('V', seq(1:9), sep=''))
)

################################################################################
# Output final GTF file
################################################################################

# Bind rows from filtered novel transcripts and TEQUILA-specific GENCODE transcripts
polished_gtf <- rbind(gencode_gtf, novel_gtf_filtered)

# Sort by chromosome and start/end coordinates
polished_gtf <- polished_gtf %>% arrange(V1, V4, V5)

# Looking at previous .esp files, it looks unnecessary to split multi-gene annotations
# for a transcript into multiple rows, so I will not be doing that before running ESPRESSO
write.table(polished_gtf,
            opt$output,
            col.names=F,
            row.names=F,
            sep='\t',
            quote=F)

# Print a success message
cat(sprintf("Successfully created polished GTF file at: %s\n", opt$output))
