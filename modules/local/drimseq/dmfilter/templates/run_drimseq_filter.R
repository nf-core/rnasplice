#!/usr/bin/env Rscript

# Author: Zifo Bioinformatics
# Email: bioinformatics@zifornd.com
# License: MIT

# NOTE: This file is a Nextflow template. Nextflow interpolates the process
#       variables and treats the backslash as an escape character, therefore
#       R's list/data.frame operator must be written as a backslash followed
#       by a dollar sign, and every literal backslash must be doubled.


# Define helper functions

#' Parse out options from a string without recourse to optparse
#'
#' @param x Long-form argument list like --opt1 val1 --opt2 val2
#'
#' @return named list of options and values similar to optparse

parse_args <- function(x) {

    args_list <- unlist(strsplit(x, ' ?--')[[1]])[-1]

    args_vals <- lapply(args_list, function(x) scan(text = x, what = 'character', quiet = TRUE))

    # Ensure the option vectors are length 2 (key/ value) to catch empty ones

    args_vals <- lapply(args_vals, function(z) { length(z) <- 2; z })

    parsed_args <- structure(
        lapply(args_vals, function(x) x[2]),
        names = lapply(args_vals, function(x) x[1])
    )

    parsed_args[!is.na(parsed_args)]

}


# Set defaults and parse the options provided via `task.ext.args`

opt <- list(
    min_samps_gene_expr    = 4,
    min_samps_feature_expr = 2,
    min_samps_feature_prop = 2,
    min_feature_expr       = 10,
    min_feature_prop       = 0.1,
    min_gene_expr          = 10,
    assay                  = "counts_dtu_scaled"
)

args_opt <- parse_args('$task.ext.args')

for (ao in names(args_opt)) {

    if (!ao %in% names(opt)) {

        stop(paste("Invalid option:", ao))

    }

    opt[[ao]] <- as(args_opt[[ao]], class(opt[[ao]]))

}


# Read the inputs staged by Nextflow

se_file <- '$se'

tx2gene_file <- '$tx2gene'


# Attach required packages

library(DRIMSeq)

library(SummarizedExperiment)


# Read the tximport transcript SummarizedExperiment: one row per transcript, with its gene ID
# in the row data, and the samples and their conditions in the column data

se <- readRDS(se_file)

if (!opt[["assay"]] %in% assayNames(se)) {

    stop(paste0("Assay '", opt[["assay"]], "' is not in the SummarizedExperiment, which has: ", paste(assayNames(se), collapse = ", ")), call. = FALSE)

}

if (!"gene_id" %in% colnames(rowData(se))) {

    stop("The SummarizedExperiment row data must contain a 'gene_id' column.", call. = FALSE)

}

samps <- as.data.frame(colData(se))

if (!"sample" %in% colnames(samps) || !"condition" %in% colnames(samps)) {

    stop("The SummarizedExperiment column data must contain 'sample' and 'condition' columns.", call. = FALSE)

}

# Change name of cols for DRIMSeq

samps <- samps[, c("sample", "condition")]

colnames(samps) <- c("sample_id", "condition")

rownames(samps) <- NULL

counts <- data.frame(
    gene_id    = rowData(se)[["gene_id"]],
    feature_id = rownames(se),
    assay(se, opt[["assay"]]),
    check.names = FALSE,
    row.names   = NULL
)

# tximport keeps transcripts missing from the tx2gene as genes of their own, which are
# not part of the annotation, so they are left out

tx2gene <- read.csv(tx2gene_file, sep = "\\t", header = TRUE, check.names = FALSE)

counts <- counts[counts\$feature_id %in% tx2gene[[1]], ]

# Filter for txs with > 0 counts across all samples

counts <- counts[rowSums(counts[, (3:ncol(counts))]) > 0, ]


# Create DRIMSeq data set

d <- dmDSdata(counts = counts, samples = samps)

# Filter out genes and features with low expression

d <- dmFilter(
    x                      = d,
    min_samps_gene_expr    = opt[["min_samps_gene_expr"]],
    min_samps_feature_expr = opt[["min_samps_feature_expr"]],
    min_samps_feature_prop = opt[["min_samps_feature_prop"]],
    min_feature_expr       = opt[["min_feature_expr"]],
    min_feature_prop       = opt[["min_feature_prop"]],
    min_gene_expr          = opt[["min_gene_expr"]]
)

# Take pre-filtered sample data from DRIMSeq object

sample.data <- DRIMSeq::samples(d)

# Take count data

d.counts <- counts(d)


# Save object to disk

saveRDS(
    object = d,
    file   = "dmDSdata.rds"
)


# Save results to disk

write.table(
    x         = sample.data,
    file      = "samples.tsv",
    sep       = "\\t",
    quote     = FALSE,
    row.names = FALSE
)

write.table(
    x         = d.counts,
    file      = "counts.tsv",
    sep       = "\\t",
    quote     = FALSE,
    row.names = FALSE
)


# Save the software versions to disk

writeLines(
    c(
        '"${task.process}":',
        paste0("    r-base: ", paste(R.version[["major"]], R.version[["minor"]], sep = ".")),
        paste0("    bioconductor-drimseq: ", as.character(packageVersion("DRIMSeq"))),
        paste0("    bioconductor-summarizedexperiment: ", as.character(packageVersion("SummarizedExperiment")))
    ),
    "versions.yml"
)


# Print session information

citation("DRIMSeq")

sessionInfo()
