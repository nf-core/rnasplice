#!/usr/bin/env Rscript

# PCA of isoform usage: the TPM of each transcript divided by the TPM of its gene, in
# each sample. Gene expression divides out, so the samples group by splicing pattern, and
# the result is written as a MultiQC scatter plot

######################################
## Functions                        ##
######################################

# Options in ext.args, e.g. '--ntop 500 --min_gene_tpm 1'
parse_args <- function(x) {
    args_list <- unlist(strsplit(x, " ?--")[[1]])[-1]
    args_vals <- lapply(args_list, function(y) scan(text = y, what = "character", quiet = TRUE))
    names(args_vals) <- vapply(args_vals, function(y) y[1], character(1))
    lapply(args_vals, function(y) y[2])
}

# MultiQC reads HTML in the description, and the values of a JSON string can't hold a double quote
html_text <- function(x) {
    x <- gsub("&", "&amp;", x, fixed = TRUE)
    x <- gsub("<", "&lt;", x, fixed = TRUE)
    x <- gsub(">", "&gt;", x, fixed = TRUE)
    gsub('"', "&quot;", x, fixed = TRUE)
}

json_number <- function(x) as.character(signif(x, 6))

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
route <- "$meta.id"
args_opt <- parse_args("$task.ext.args")
ntop <- as.integer(if (is.null(args_opt[["ntop"]])) 500 else args_opt[["ntop"]])
min_gene_tpm <- as.numeric(if (is.null(args_opt[["min_gene_tpm"]])) 1 else args_opt[["min_gene_tpm"]])

tpm <- read.delim("$tpm", check.names = FALSE)
samples <- setdiff(colnames(tpm), c("tx", "gene_id"))
abundance <- as.matrix(tpm[, samples, drop = FALSE])
rownames(abundance) <- tpm[["tx"]]

sample_conditions <- read.csv("$conditions", colClasses = "character")
condition <- sample_conditions[["condition"]][match(samples, sample_conditions[["sample"]])]
condition[is.na(condition)] <- "unknown"

######################################
## Isoform usage                    ##
######################################

# Genes with more than one isoform, expressed in every sample, so that usage is defined
gene_tpm <- rowsum(abundance, tpm[["gene_id"]])
isoforms_per_gene <- table(tpm[["gene_id"]])[rownames(gene_tpm)]
expressed <- apply(gene_tpm >= min_gene_tpm, 1, all)
kept_genes <- rownames(gene_tpm)[expressed & isoforms_per_gene > 1]

kept <- tpm[["gene_id"]] %in% kept_genes
usage <- abundance[kept, , drop = FALSE] / gene_tpm[tpm[["gene_id"]][kept], , drop = FALSE]

# The most variable isoforms; constant ones carry no information
variances <- apply(usage, 1, var)
usage <- usage[variances > 0, , drop = FALSE]
variances <- variances[variances > 0]
usage <- usage[order(variances, decreasing = TRUE)[seq_len(min(ntop, nrow(usage)))], , drop = FALSE]

message(
    length(kept_genes), " genes with more than one isoform and at least ", min_gene_tpm,
    " TPM in every sample; PCA of the ", nrow(usage), " most variable isoforms"
)

if (length(samples) < 3 || nrow(usage) < 2) {
    message(
        "Skipping the isoform usage PCA: it needs at least 3 samples and 2 variable isoforms, found ",
        length(samples), " samples and ", nrow(usage), " isoforms"
    )
    quit(save = "no", status = 0)
}

######################################
## PCA                              ##
######################################

# n samples have at most n - 1 components with any variance
pca <- prcomp(t(usage), center = TRUE, scale. = FALSE, rank. = min(length(samples) - 1, nrow(usage)))
coordinates <- pca[["x"]]
explained <- (pca[["sdev"]]^2 / sum(pca[["sdev"]]^2))[seq_len(ncol(coordinates))]

write.table(
    data.frame(sample = samples, condition = condition, coordinates[samples, , drop = FALSE], check.names = FALSE),
    paste0(prefix, ".isoform_usage_pca.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE
)

write.table(
    data.frame(pc = colnames(coordinates), variance_explained = signif(explained, 6)),
    paste0(prefix, ".isoform_usage_pca_variance.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE
)

######################################
## MultiQC                          ##
######################################

# Okabe-Ito colours without black and grey, then HCL colours past seven conditions
conditions <- unique(condition)
colours <- if (length(conditions) <= 7) {
    unname(palette.colors(palette = "Okabe-Ito"))[2:8][seq_along(conditions)]
} else {
    hcl.colors(length(conditions), "Dark 3")
}
names(colours) <- conditions

legend <- paste0(
    "<span style='color: ", colours, "'>&#9679;</span> ", html_text(conditions),
    collapse = ", "
)
description <- paste0(
    "Principal components of isoform usage, the TPM of each transcript divided by the TPM of its gene, ",
    "for the ", nrow(usage), " most variable isoforms of the ", length(kept_genes), " genes with more than ",
    "one isoform and at least ", min_gene_tpm, " TPM in every sample. Gene expression divides out, ",
    "so samples group by splicing pattern: check that they group by condition, and look for outliers, ",
    "before reading the differential results. Conditions: ", legend, "."
)
# MultiQC takes the % in the axis labels for the unit of the axes, so the suffixes are set empty
axis_label <- function(pc) sprintf("PC%d (%.1f%% of variance)", pc, 100 * explained[pc])

points <- sprintf(
    '"%s": {"x": %s, "y": %s, "color": "%s"}',
    samples, json_number(coordinates[samples, 1]), json_number(coordinates[samples, 2]), colours[condition]
)

writeLines(
    c(
        "{",
        sprintf('"id": "isoform_usage_pca_%s",', route),
        '"parent_id": "splicing",',
        '"parent_name": "Splicing",',
        sprintf('"section_name": "Isoform usage PCA (%s)",', route),
        sprintf('"description": "%s",', description),
        '"plot_type": "scatter",',
        sprintf(
            '"pconfig": {"id": "isoform_usage_pca_%s_plot", "title": "Isoform usage PCA (%s)", "xlab": "%s", "ylab": "%s", "xsuffix": "", "ysuffix": ""},',
            route, route, axis_label(1), axis_label(2)
        ),
        '"data": {',
        paste(points, collapse = ", "),
        "}",
        "}"
    ),
    paste0(prefix, ".isoform_usage_pca_mqc.json")
)
