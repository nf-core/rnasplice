#!/usr/bin/env Rscript

# PCA of the PSI of SUPPA2 events across samples. PSI is computed per event, so unlike
# isoform shares it carries no sum-to-one constraint between rows. The events with a PSI in
# every sample are kept, and of them the most variable, then the PSI is centred, not
# scaled, as in psichomics. The tables are written for CUSTOM_SPLICINGSUMMARY to plot

######################################
## Functions                        ##
######################################

# Options in ext.args, e.g. '--ntop 500'
parse_args <- function(x) {
    args_list <- unlist(strsplit(x, " ?--")[[1]])[-1]
    args_vals <- lapply(args_list, function(y) scan(text = y, what = "character", quiet = TRUE))
    names(args_vals) <- vapply(args_vals, function(y) y[1], character(1))
    lapply(args_vals, function(y) y[2])
}

######################################
## Versions                         ##
######################################

# Written first, as the script stops early when there is too little data for a PCA
writeLines(
    c('"${task.process}":', paste0("    r-base: ", R.version[["major"]], ".", R.version[["minor"]])),
    "versions.yml"
)

######################################
## Inputs                           ##
######################################

prefix <- "$prefix"
args_opt <- parse_args("$task.ext.args")
ntop <- as.integer(if (is.null(args_opt[["ntop"]])) 500 else args_opt[["ntop"]])

skip <- function(reason) {
    message("Skipping the PSI PCA: ", reason)
    quit(save = "no", status = 0)
}

if (file.size("$psi") == 0) {
    skip("the PSI matrix is empty")
}

# The header has one field less than the rows, so the event IDs become the row names, as
# text. SUPPA2 writes 'nan' for an event with no expression, and releases before 2.0 wrote -1
psi <- as.matrix(read.delim(
    "$psi",
    check.names = FALSE,
    na.strings  = c("nan", "NaN", "NA", "")
))
psi[psi < 0] <- NA

######################################
## Events                           ##
######################################

# Events with a PSI in every sample, then the most variable; constant ones carry no information
quantified <- psi[stats::complete.cases(psi), , drop = FALSE]
variances <- apply(quantified, 1, stats::var)
variable <- quantified[variances > 0, , drop = FALSE]
variances <- variances[variances > 0]
top <- variable[order(variances, decreasing = TRUE)[seq_len(min(ntop, nrow(variable)))], , drop = FALSE]

message(
    nrow(psi), " events, ", nrow(quantified), " with a PSI in every sample, ", nrow(variable),
    " variable; PCA of the ", nrow(top), " most variable"
)

if (ncol(top) < 3 || nrow(top) < 2) {
    skip(paste0(
        "it needs at least 3 samples and 2 variable events, found ",
        ncol(top), " samples and ", nrow(top), " events"
    ))
}

######################################
## PCA                              ##
######################################

# n samples have at most n - 1 components with any variance
pca <- stats::prcomp(t(top), center = TRUE, scale. = FALSE, rank. = min(ncol(top) - 1, nrow(top)))
coordinates <- pca[["x"]]
explained <- (pca[["sdev"]]^2 / sum(pca[["sdev"]]^2))[seq_len(ncol(coordinates))]

write.table(
    data.frame(sample = rownames(coordinates), signif(coordinates, 6), check.names = FALSE),
    paste0(prefix, ".psi_pca.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE
)

write.table(
    data.frame(pc = colnames(coordinates), variance_explained = signif(explained, 6), events = nrow(top)),
    paste0(prefix, ".psi_pca_variance.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE
)
