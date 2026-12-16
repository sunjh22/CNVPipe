#!/usr/bin/env Rscript

suppressMessages(library(CNVfilteR))
suppressMessages(library(dplyr))
suppressMessages(library(BSgenome.Hsapiens.UCSC.hg38))

options(scipen = 999)

# Get arguments.
args <- commandArgs(trailingOnly = TRUE)
cnv_file <- args[1]
vcf_file <- args[2]
out_file <- args[3]
vcf_source <- args[4]

cnv <- read.delim(cnv_file, stringsAsFactors = FALSE)

# Handle empty CNV input gracefully
if (nrow(cnv) == 0) {
    cnv$CNVfilteR <- character(0)
    write.table(subset(cnv, select = -c(sample)), file = out_file, sep = '\t', quote = FALSE, row.names = FALSE)
    quit(save = "no", status = 0)
}

# Load copy number data
cnv_gr <- loadCNVcalls(cnvs.file = cnv_file, chr.column = 'chromosome', start.column = 'start', end.column = 'end',
                       cnv.column = 'cnv', sample.column = 'sample', genome = 'hg38')
temp_cnv_gr <- trim(cnv_gr)

# Load variant data, only 'PASS' variant will be included
vcfs <- loadVCFs(vcf.files = vcf_file, cnvs.gr = temp_cnv_gr, min.total.depth = 5, vcf.source = vcf_source, genome = 'hg38')

# Filter
cnv_filter <- filterCNVs(temp_cnv_gr, vcfs)

# Get filtered CNVs
filtered <- cnv_filter$cnvs[cnv_filter$cnvs$filter == TRUE]
if (length(filtered) == 0) {
    cnv$CNVfilteR <- 'True'
} else {
    filtered0 <- data.frame(
        chromosome = as.character(seqnames(filtered)),
        start = start(filtered),
        end = end(filtered),
        CNVfilteR = rep('False', length(filtered)),
        stringsAsFactors = FALSE
    )
    filtered0 <- dplyr::distinct(filtered0)
    cnv <- dplyr::left_join(cnv, filtered0, by = c('chromosome', 'start', 'end'))
    cnv$CNVfilteR[is.na(cnv$CNVfilteR)] <- 'True'
}

write.table(subset(cnv, select = -c(sample)), file = out_file, sep = '\t', quote = FALSE, row.names = FALSE)

