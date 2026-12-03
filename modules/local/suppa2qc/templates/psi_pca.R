#!/usr/bin/env Rscript

# PCA of the PSI of SUPPA2 local events across samples, following psichomics
# (Saraiva-Agostinho and Barbosa-Morais, Nucleic Acids Research 2019):
#   1. a PSI is missing where its event has too little expression in a sample, as with the
#      minReads of psichomics::quantifySplicing, here in TPM, the unit SUPPA2 works in;
#   2. events with more missing values than allowed are dropped, and the missing values of
#      the others are replaced with the median PSI of the event (psichomics::performPCA).
#      Events with no PSI in any sample are dropped first, as they have no median;
#   3. the PSI is centred, not scaled;
#   4. the contribution of each event to PC1 and PC2 is computed as in
#      psichomics::calculateLoadingsContribution.
# The tables are written for CUSTOM_SPLICINGSUMMARY to plot

######################################
## psichomics functions             ##
######################################

# From psichomics 1.38.1 (https://github.com/nuno-agostinho/psichomics, commit e3d5f4b6,
# R/analysis_dimReduction.R and R/analysis_dimReduction_pca.R), MIT licence:
#   Copyright (c) 2015-2026 Nuno Agostinho
#   Permission is hereby granted, free of charge, to any person obtaining a copy of this
#   software and associated documentation files (the "Software"), to deal in the Software
#   without restriction, including without limitation the rights to use, copy, modify,
#   merge, publish, distribute, sublicense, and/or sell copies of the Software, and to
#   permit persons to whom the Software is furnished to do so, subject to the following
#   conditions: The above copyright notice and this permission notice shall be included in
#   all copies or substantial portions of the Software. THE SOFTWARE IS PROVIDED "AS IS",
#   WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED.
# Changes: only the PCA branch of reduceDimensionality is kept; the event annotation of the
# loadings table, which needs the psichomics annotation, is left out; base R medians replace
# the Rfast ones, with the same result; `x[["y"]]` replaces the dollar accessor, which Nextflow templates
# would read as a variable

performPCA <- function(data, center=TRUE, scale.=FALSE,
                       missingValues=round(0.05 * nrow(data)), ...) {
    reduceDimensionality(data, missingValues=missingValues,
                         center=center, scale.=scale., ...)
}

reduceDimensionality <- function(data, center=TRUE, scale.=FALSE,
                                 missingValues=round(0.05 * ncol(data)), ...) {
    # Get loadings (columns) with less than a given percentage of NAs
    nas <- colSums(is.na(data))
    data <- data[ , nas <= missingValues, drop=FALSE]

    if (ncol(data) == 0) {
        warning("Empty data input. ",
                "Try increasing the tolerance for missing values.")
        return(NULL)
    }

    # Replace NAs with the medians for each loading (column)
    medians <- apply(data, 2, median, na.rm=TRUE)
    nas <- colSums(is.na(data))
    data[is.na(data)] <- rep(medians, nas)

    # Perform principal component analysis
    res <- prcomp(data, center=center, scale.=scale., ...)

    # Result is useless if it only has one point
    if ("x" %in% names(res) && nrow(res[["x"]]) == 1) res <- NULL
    return(res)
}

calculateLoadingsContribution <- function(pca, pcX=1, pcY=2) {
    loadings <- data.frame(pca[["rotation"]], check.names=FALSE)[, c(pcX, pcY)]
    sdev <- pca[["sdev"]][c(pcX, pcY)]
    # Get a proportional value to eigenvalues based on standard deviation
    eigenvalue <- sdev ^ 2
    # Correlation between variables and principal components
    varCorr <- t(loadings) * sdev
    quality <- varCorr ^ 2
    # Total contribution of the variables for the selected PCs
    contr <- quality * 100 / rowSums(quality)
    totalContr <- colSums(contr * eigenvalue) / sum(eigenvalue)

    table <- cbind(loadings, t(contr)/colSums(t(contr))*100,
                   totalContr/sum(totalContr)*100)
    values <- sprintf("PC%s loading", c(pcX, pcY))
    colnames(table) <- c(
        values,
        sprintf("Contribution to PC%s (%%)", c(pcX, pcY)),
        sprintf("Contribution to PC%s and PC%s (%%)", pcX, pcY))

    # Sort by total contribution to principal components
    table <- table[order(table[ , ncol(table)], decreasing=TRUE), ]
    table <- cbind("Rank"=seq(nrow(table)), table)
    return(table)
}

######################################
## Functions                        ##
######################################

# Options in ext.args, e.g. '--min_tpm 1 --missing_fraction 0.05'
parse_args <- function(x) {
    args_list <- unlist(strsplit(x, " ?--")[[1]])[-1]
    args_vals <- lapply(args_list, function(y) scan(text = y, what = "character", quiet = TRUE))
    names(args_vals) <- vapply(args_vals, function(y) y[1], character(1))
    lapply(args_vals, function(y) y[2])
}

# SUPPA2 tables: the header has one field less than the rows, so the first column (event
# or transcript IDs) becomes the row names, as text
read_suppa <- function(path) {
    as.matrix(read.delim(path, check.names = FALSE, na.strings = c("nan", "NaN", "NA", "")))
}

skip <- function(reason) {
    message("Skipping the PSI PCA: ", reason)
    quit(save = "no", status = 0)
}

######################################
## Versions                         ##
######################################

# Written first, as the script stops early when there is too little data for a PCA
writeLines(
    c(
        '"${task.process}":',
        paste0("    r-base: ", R.version[["major"]], ".", R.version[["minor"]]),
        # Not installed: the release the PCA functions above were copied from
        '    psichomics: "1.38.1"'
    ),
    "versions.yml"
)

######################################
## Inputs                           ##
######################################

prefix <- "$prefix"
args_opt <- parse_args("$task.ext.args")
min_tpm <- as.numeric(if (is.null(args_opt[["min_tpm"]])) 1 else args_opt[["min_tpm"]])
missing_fraction <- as.numeric(if (is.null(args_opt[["missing_fraction"]])) 0.05 else args_opt[["missing_fraction"]])

if (file.size("$psi") == 0) {
    skip("the PSI matrix is empty")
}

# SUPPA2 writes 'nan' for an event it can't quantify, and releases before 2.0 wrote -1
psi <- read_suppa("$psi")
if (nrow(psi) == 0) {
    skip("the PSI matrix has no events")
}
psi[psi < 0] <- NA
tpm <- read_suppa("$tpm")
events <- read.delim("$ioe", colClasses = "character")

if (ncol(psi) < 3) {
    skip(paste0("it needs at least 3 samples, found ", ncol(psi)))
}

######################################
## Expression of each event         ##
######################################

# The TPM of an event in a sample is the sum of the TPM of its transcripts, as for the
# --total-filter of SUPPA2 psiPerEvent. A PSI is missing where it is below min_tpm
events <- events[events[["event_id"]] %in% rownames(psi), ]
transcripts <- strsplit(events[["total_transcripts"]], ",", fixed = TRUE)
pairs <- data.frame(
    event_id   = rep(events[["event_id"]], lengths(transcripts)),
    transcript = unlist(transcripts)
)
pairs <- pairs[pairs[["transcript"]] %in% rownames(tpm), ]
event_tpm <- rowsum(tpm[pairs[["transcript"]], colnames(psi), drop = FALSE], pairs[["event_id"]])

expressed <- matrix(FALSE, nrow(psi), ncol(psi), dimnames = dimnames(psi))
found <- intersect(rownames(psi), rownames(event_tpm))
expressed[found, ] <- event_tpm[found, colnames(psi), drop = FALSE] >= min_tpm
psi[!expressed] <- NA

######################################
## PCA                              ##
######################################

# psichomics takes the samples as rows. An event with no PSI in any sample has no median
# to fill with, and would stop prcomp where the missing values allowed reach the number of
# samples, so it is dropped first
data <- t(psi)
data <- data[, colSums(!is.na(data)) > 0, drop = FALSE]
missing_values <- round(missing_fraction * nrow(data))
pca <- performPCA(data, center = TRUE, scale. = FALSE, missingValues = missing_values)
used <- if (is.null(pca)) 0 else nrow(pca[["rotation"]])

message(
    nrow(psi), " events; PSI missing below ", min_tpm, " TPM; ", used,
    " events with at most ", missing_values, " missing values, filled with the median PSI of the event"
)

if (used < 2 || sum(pca[["sdev"]]^2) == 0) {
    skip(paste0("it needs at least 2 events with variable PSI, found ", used, " events"))
}

# n samples have at most n - 1 components with any variance
components <- seq_len(min(nrow(data) - 1, used))
coordinates <- pca[["x"]][, components, drop = FALSE]
explained <- (pca[["sdev"]]^2 / sum(pca[["sdev"]]^2))[components]

write.table(
    data.frame(sample = rownames(coordinates), signif(coordinates, 6), check.names = FALSE),
    paste0(prefix, ".psi_pca.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE
)

write.table(
    data.frame(pc = colnames(coordinates), variance_explained = signif(explained, 6), events = used),
    paste0(prefix, ".psi_pca_variance.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE
)

# SUPPA2 event IDs are '<gene>;<type>:<coordinates>'
contribution <- calculateLoadingsContribution(pca)
event_id <- rownames(contribution)
write.table(
    data.frame(
        contribution["Rank"],
        "Event ID"   = event_id,
        "Gene"       = sub(";.*", "", event_id),
        "Event type" = sub(":.*", "", sub("^[^;]*;", "", event_id)),
        signif(contribution[-1], 6),
        check.names  = FALSE
    ),
    paste0(prefix, ".psi_pca_loadings.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE
)
