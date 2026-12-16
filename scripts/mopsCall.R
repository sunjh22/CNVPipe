#!/usr/bin/env Rscript

suppressMessages(library(cn.mops))
suppressMessages(library(magrittr))

options(scipen = 999)

# Get arguments.
args <- commandArgs(trailingOnly = TRUE)
x_species <- args[1]
result_dir <- args[2]
bin_size <- as.integer(args[3])
threads <- as.integer(args[4])
bam_files <- tail(args, -4)

# Get arguments from snakemake
# result_dir <- snakemake@params[['resDir']]
# bin_size <- as.integer(snakemake@params[['binSize']])
# threads <- as.integer(snakemake@threads)
# bam_files <- snakemake@input[['bam']]

# Reference sequence names for different species
human_chroms <- paste('chr', c(as.character(seq(22)), "X"), sep = '')
rice_chroms  <- c('NC_029256.1','NC_029257.1','NC_029258.1','NC_029259.1','NC_029260.1',
                  'NC_029261.1','NC_029262.1','NC_029263.1','NC_029264.1','NC_029265.1',
                  'NC_029266.1','NC_029267.1')

if (x_species == 'human') {
    bam_data_ranges <- getReadCountsFromBAM(bam_files, refSeqNames = human_chroms,
                                            WL = bin_size, parallel = threads)
} else if (x_species == 'rice') {
    bam_data_ranges <- getReadCountsFromBAM(bam_files, refSeqNames = rice_chroms,
                                            WL = bin_size, parallel = threads)
} else {
    bam_data_ranges <- getReadCountsFromBAM(bam_files, WL = bin_size, parallel = threads)
}

# seq_names <- if(x_species=='human') human_ref else rice_ref
# bam_data_ranges <- getReadCountsFromBAM(bam_files, refSeqNames = seq_names, WL = bin_size, parallel = threads)

# Call CNVS and calculate integer copy numbers.
results <- cn.mops(bam_data_ranges, parallel = threads) %>% calcIntegerCopyNumbers()
cnvs <- cnvs(results)

# Function to format cn.mops result GRanges to bed-like data.frame.
granges_to_bed <- function(gr) {
    if (length(gr) == 0) {
        return(data.frame(
            chrom = character(0),
            chromStart = integer(0),
            chromEnd = integer(0),
            copyNumber = character(0),
            median = numeric(0),
            stringsAsFactors = FALSE
        ))
    }
    bed <- data.frame(
        chrom = as.character(seqnames(gr)),
        chromStart = start(ranges(gr)),
        chromEnd = end(ranges(gr)),
        copyNumber = sub("^CN", "", gr$CN),
        median = gr$median,
        stringsAsFactors = FALSE
    )
    return(bed)
}

# Function to write bed-like data.frame to bed file.
write_bed <- function(bed, file_name) {
    write.table(bed, file = file_name, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
}

# Function to write a particular sample in cn.mops result GRanges to bed file.
write_sample_cnvs <- function(sample_name, cnv_results) {
    if (length(cnv_results) == 0) {
        sample_cnvs <- cnv_results
    } else {
        sample_cnvs <- cnv_results[cnv_results$sampleName == sample_name]
    }
    bed <- granges_to_bed(sample_cnvs)
    file_name <- sub("\\.bam$", ".temp.bed", sample_name)
    path <- file.path(result_dir, file_name)
    write_bed(bed, path)
}

# Output CNV bed files for all input samples.
sapply(basename(bam_files), write_sample_cnvs, cnv_results = cnvs)
# save.image(file = paste0(result_dir, "cnmops_wgs.RData"))
