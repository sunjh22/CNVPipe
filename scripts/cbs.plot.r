#!/usr/bin/env Rscript
# This Rscript performs CBS segmentation for single-cell CNV profiles.
# Usage: Rscript cbs.plot.r <gc-content-file> <varbin-data> <output> <ploidy-file> <ploidy> [bad-bins]

suppressMessages(library(DNAcopy))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 5) {
    stop("Usage: Rscript cbs.plot.r <gc-content-file> <varbin-data> <output> <ploidy-file> <ploidy> [bad-bins]")
}

# Normalize reads count in bins by GC content
lowess.gc <- function(jtkx, jtky) {
    jtklow <- lowess(jtkx, log(jtky), f = 0.05)
    jtkz <- approx(jtklow$x, jtklow$y, jtkx)
    return(exp(log(jtky) - jtkz$y))
}

parse.ploidy <- function(ploidy_arg) {
    if (is.null(ploidy_arg) || is.na(ploidy_arg) || !nzchar(trimws(ploidy_arg)) || tolower(trimws(ploidy_arg)) == "auto") {
        return(seq(1.5, 5.5, 0.05))
    }
    vals <- suppressWarnings(as.numeric(strsplit(trimws(ploidy_arg), "/")[[1]]))
    if (length(vals) == 0 || any(is.na(vals)) || any(vals <= 0)) {
        stop(paste0("Invalid ploidy specification: '", ploidy_arg, "'. Use 'auto', a number like '2', or '/'-separated candidates like '1.7/2/3/3.3'."))
    }
    return(vals)
}

cbs.segment01 <- function(bad.bins, varbin.gc, varbin.data, outputfile, ploidyFile, ploidy_arg, alpha, nperm, undo.prune, min.width) {
    gc <- read.table(varbin.gc, header = TRUE)

    chrom.numeric <- sub('^chr', '', as.character(gc$chrom))
    chrom.numeric[chrom.numeric == "X"] <- "23"
    chrom.numeric[chrom.numeric == "Y"] <- "24"
    chrom.numeric <- as.numeric(chrom.numeric)

    thisRatio <- read.table(varbin.data, header = TRUE)
    thisRatio$chrom <- chrom.numeric
    a <- thisRatio$count + 1
    thisRatio$ratio <- a / mean(a)
    thisRatio$gc.content <- gc$gc.content
    thisRatio$lowratio <- lowess.gc(thisRatio$gc.content, thisRatio$ratio)

    if (!is.null(bad.bins) && !is.na(bad.bins) && nzchar(trimws(bad.bins))) {
        bad <- read.table(bad.bins, header = FALSE)
        thisRatioNobad <- thisRatio[which(bad[, 1] == 0), ]
    } else {
        thisRatioNobad <- thisRatio
    }

    sampleName <- sub("\\.varbin\\.txt$", "", basename(varbin.data))
    # segment and smooth bin, here lowratio was logged by 2
    set.seed(25)
    CNA.object <- CNA(log(thisRatioNobad$lowratio, base = 2), thisRatioNobad$chrom, thisRatioNobad$start,
                      data.type = "logratio", sampleid = sampleName)
    smoothed.CNA.object <- smooth.CNA(CNA.object)
    segment.smoothed.CNA.object <- segment(smoothed.CNA.object, alpha = alpha, nperm = nperm, undo.splits = "prune",
                                           undo.prune = undo.prune, min.width = min.width)
    thisShort <- segment.smoothed.CNA.object[[2]]

    m <- matrix(data = 0, nrow = nrow(thisRatioNobad), ncol = 1)
    prevEnd <- 0
    for (i in seq_len(nrow(thisShort))) {
        thisStart <- prevEnd + 1
        thisEnd <- prevEnd + thisShort$num.mark[i]
        m[thisStart:thisEnd, 1] <- 2^thisShort$seg.mean[i]
        prevEnd <- thisEnd
    }

    thisRatioNobad$seg.mean.LOWESS <- m[, 1]

    # Estimate/select best ploidy multiplier by least-squares fit against integer copy numbers
    multiplier <- parse.ploidy(ploidy_arg)
    ratio <- thisRatioNobad$seg.mean.LOWESS
    square_sum_vector <- numeric(length(multiplier))
    for (i in seq_along(multiplier)) {
        tmp_multi_ratio <- ratio * multiplier[i]
        tmp_round_ratio <- round(tmp_multi_ratio)
        square_sum_vector[i] <- sum((tmp_multi_ratio - tmp_round_ratio)^2)
    }
    best_idx <- which.min(square_sum_vector)
    best_multi <- multiplier[best_idx]
    best_sse <- square_sum_vector[best_idx]

    thisRatioNobad$cn <- round(thisRatioNobad$seg.mean.LOWESS * best_multi)

    # Write per-sample ploidy file (avoids parallel append race conditions)
    cat(sampleName, best_multi, best_sse, file = ploidyFile, sep = '\t', append = FALSE)
    cat('\n', file = ploidyFile, append = TRUE)

    write.table(thisRatioNobad, file = outputfile, sep = "\t", quote = FALSE, row.names = FALSE)
}

bad_bins_arg <- if (length(args) >= 6) args[6] else ""
cbs.segment01(
    bad.bins = bad_bins_arg,
    varbin.gc = args[1],
    varbin.data = args[2],
    outputfile = args[3],
    ploidyFile = args[4],
    ploidy_arg = args[5],
    alpha = 0.0001,
    nperm = 1000,
    undo.prune = 0.05,
    min.width = 5
)

