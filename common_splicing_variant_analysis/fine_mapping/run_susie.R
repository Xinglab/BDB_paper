# Load required R modules and libraries
# module add r/4.1.0
library(data.table)     # For efficient data frame operations
library(Matrix)         # For sparse matrix operations
library(susieR)         # For fine mapping analysis
library(dplyr)          # For data manipulation
library(Rfast)          # For fast numerical operations
library(optparse)       # For command line argument parsing

# Set random seed for reproducibility of results
set.seed(2025)

# Define command line arguments that the script will accept
option_list <- list(
    make_option(c("-c", "--chunk"), 
                type = "character",
                help = "Input chunk file containing list of splice junctions",
                metavar = "FILE"),
    
    make_option(c("-d", "--dir"), 
                type = "character",
                help = "Directory containing fine mapping preparation files",
                metavar = "DIRECTORY"),
    
    make_option(c("-o", "--outdir"), 
                type = "character",
                help = "Directory where results will be written",
                metavar = "DIRECTORY")
)

# Set up the argument parser with description of the script's purpose
opt_parser <- OptionParser(option_list = option_list,
                          description = "Process splice junction QTL data using SuSiE fine mapping")
opt <- parse_args(opt_parser)

# Check if required arguments are provided, if not, show help and stop execution
if (is.null(opt$chunk) || is.null(opt$dir) || is.null(opt$outdir)) {
    print_help(opt_parser)
    stop("All arguments --chunk, --dir, and --outdir are required.")
}

# Assign parsed arguments to working variables
chunk <- opt$chunk
fine_mapping_prep_dir <- opt$dir
outdir <- opt$outdir

# Create output directory if it doesn't exist
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

# Read the list of splice junctions to process
sj_list = fread(paste0(chunk), header = F)
sjs = as.vector(sj_list$V1)

# Process each splice junction
for (sj in sjs) {
    
    # Read the QTL IDs for this splice junction
    ID = fread(paste0(fine_mapping_prep_dir, "/", sj, ".sjqtl_IDs.txt"), header = F)
    ID <- ID$V1
    n = length(ID)
    
    # Load the pairwise linkage disequilibrium (LD) matrix
    pairwise_ld = fread(paste0(fine_mapping_prep_dir, "/", sj, ".pairwise_ld.gz"))
    n_rec = dim(pairwise_ld)[1]
    
    # Match SNP IDs to their indices and remove any missing values
    pairwise_ld$V1_ind = match(pairwise_ld$SNP_A, ID)
    pairwise_ld$V2_ind = match(pairwise_ld$SNP_B, ID)
    na_ind = apply(pairwise_ld, 1, anyNA)
    pairwise_ld = pairwise_ld[!na_ind, ]
    
    # Construct the full LD matrix using sparse matrix operations
    # This creates a symmetric matrix with ones on the diagonal
    ldmat = sparseMatrix(i = pairwise_ld$V1_ind, 
                        j = pairwise_ld$V2_ind, 
                        x = pairwise_ld$R, 
                        dims = c(n, n), 
                        dimnames = list(ID, ID)) +
            sparseMatrix(i = pairwise_ld$V2_ind, 
                        j = pairwise_ld$V1_ind, 
                        x = pairwise_ld$R, 
                        dims = c(n, n), 
                        dimnames = list(ID, ID)) +
            sparseMatrix(i = 1:n, 
                        j = 1:n, 
                        x = rep(1, n), 
                        dims = c(n, n), 
                        dimnames = list(ID, ID))
    ldmat = as.matrix(ldmat)
    
    # Initialize SuSiE analysis parameters
    vary = 1  # Initial variance parameter
    # Load summary statistics for this splice junction
    sumstat = fread(paste0(fine_mapping_prep_dir, "/", sj, ".sjqtl_sumstat.txt.gz"))
    
    # Get sample size from auxiliary file
    sample_size = as.numeric(readLines(paste0(fine_mapping_prep_dir, "/", sj, '.sample_counts.txt')))
    
    # Try fitting SuSiE model with decreasing numbers of causal variants (L)
    # Start with L=10 and decrease until convergence
    for (l in c(10:1)) {
        mod = tryCatch({
            susie_rss(bhat = sumstat$beta, 
                     shat = sumstat$se, 
                     n = sample_size, 
                     R = ldmat, 
                     L = l, 
                     var_y = vary, 
                     min_abs_corr = 0.5, 
                     estimate_residual_variance = TRUE)
        }, error = function(cond) {
            return(NA)
        })
        
        # Break if model converges
        if (!is.na(mod[1])) {
            break
        }
    }
    
    # Handle cases where model fails to converge
    if (is.na(mod[1])) {
        message(paste(sj, "still failed to converge with max signal = 1"))
    } else {
        message(paste(sj, "converged with max signal =", l))
        
        # Extract credible sets from the model
        cs = summary(mod)[[2]][, 5]
        if (!is.null(cs)) {
            # If we found 10 or more signals, try increasing L to find more
            if (length(cs) >= 10) {
                for (l in c(11:100)) {
                    mod2 = tryCatch({
                        susie_rss(bhat = sumstat$beta, 
                                shat = sumstat$se, 
                                n = sample_size, 
                                R = ldmat, 
                                L = l, 
                                var_y = vary, 
                                min_abs_corr = 0.5, 
                                estimate_residual_variance = TRUE)
                    }, error = function(cond) {
                        return(NA)
                    })
                    
                    # Handle different outcomes of model fitting
                    if (is.na(mod2[1])) {
                        message(paste("Secondary information:", sj, "failed with max signal =", l, "stick with", l-1))
                        cs = summary(mod)[[2]][, 5]
                        break
                    } else if (length(summary(mod2)[[2]][, 5]) < l) {
                        message(paste("Secondary information:", sj, "has #CS < max signal", l))
                        cs = summary(mod)[[2]][, 5]
                        break
                    } else if (length(summary(mod2)[[2]][, 5]) >= l) {
                        mod = mod2
                    }
                }
            }
            
            # Process and save results
            # Extract indices of variants in credible sets
            index = as.numeric(unlist(strsplit(cs, ',')))
            selected = sumstat[index, ]
            selected$index = index
            
            # Join with model variable information
            out = left_join(selected, summary(mod)$vars, c("index" = "variable"))
            out$sj = sj
            #out$chr = rep(chr, dim(out)[1])  # Chromosome info commented out
            out$ID = paste(out$chr, out$ID, sep = ":")
            
            # Write results to file
            write.table(out[, c(8, 1:4, 6:7)], 
                       file.path(outdir, paste0(sj, ".susie_out.txt")), 
                       row.names = F, 
                       col.names = T, 
                       quote = F)
            message(paste(sj, "finished"))
        } else {
            # Handle case where no credible sets are found
            message(paste(sj, "has no CS"))
        }
    }
}
