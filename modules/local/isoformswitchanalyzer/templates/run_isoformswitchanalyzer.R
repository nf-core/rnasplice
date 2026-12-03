#!/usr/bin/env Rscript

# Scripts adjusted from Bioconductor and IsoformSwitchAnalyzeR source code
# Please see following for details:
# https://bioconductor.org/packages/devel/bioc/vignettes/IsoformSwitchAnalyzeR/inst/doc/IsoformSwitchAnalyzeR.html
# and
# https://github.com/kvittingseerup/IsoformSwitchAnalyzeR
# respectivly

# NOTE: This file is a Nextflow template. Nextflow interpolates the process
#       variables and treats the backslash as an escape character, therefore
#       R's list/data.frame operator must be written as a backslash followed
#       by a dollar sign, and every literal backslash must be doubled.


# Read the process inputs

salmon_output <- getwd() # every Salmon quant directory is staged here

gtf <- '$gtf'

transcript_sequences <- '$transcript_sequences'

samplesheet <- '$samplesheet'

reference <- '$reference'

target <- '$target'

blocking <- '${meta.blocking ?: ''}'

# Set defaults and parse the options provided via `task.ext.args`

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

# ignore_tx_version matches transcript IDs without everything after their first period,
# which is how IsoformSwitchAnalyzeR removes a version

opt <- list(ignore_tx_version = FALSE)

args_opt <- parse_args('$task.ext.args')

for (ao in names(args_opt)) {

    if (!ao %in% names(opt)) {

        stop(paste("Invalid option:", ao))

    }

    opt[[ao]] <- as(args_opt[[ao]], class(opt[[ao]]))

}

ignore_tx_version <- opt[['ignore_tx_version']]

alpha <- as.numeric('$alpha') # Must be >= 0 and <= 1

dIFcutoff <- as.numeric('$dIF') # Must be >= 0 and <= 1

pathToOutput <- 'results'


# Attach required packages

suppressPackageStartupMessages(library(IsoformSwitchAnalyzeR))


# Redefine high level functions to add alpha and dIFcutoff

isoformSwitchAnalysisPart1 <- function(

    # Arguments

    switchAnalyzeRlist,
    pathToGTF           = NULL,
    pathToOutput        = NULL,
    alpha               = NULL,
    dIFcutoff           = NULL
) {
    isConditional <- switchAnalyzeRlist\$sourceId != 'preDefinedSwitches'

    # preFilter
    if(isConditional) {
        switchAnalyzeRlist <-
            preFilter(
                switchAnalyzeRlist = switchAnalyzeRlist,
                removeSingleIsoformGenes = TRUE,
                quiet = TRUE,
                alpha = alpha,
                dIFcutoff = dIFcutoff
            )

    }

    # Test isoform switches
    if(isConditional) {

        if(any( switchAnalyzeRlist\$conditions\$nrReplicates > 5)) {
            switchAnalyzeRlist <-
                isoformSwitchTestSatuRn(
                    switchAnalyzeRlist,
                    reduceToSwitchingGenes = TRUE,
                    quiet = TRUE,
                    alpha = alpha,
                    dIFcutoff = dIFcutoff
                )

        } else {
            switchAnalyzeRlist <-
                isoformSwitchTestDEXSeq(
                    switchAnalyzeRlist,
                    reduceToSwitchingGenes = FALSE,
                    quiet = TRUE,
                    alpha = alpha,
                    dIFcutoff = dIFcutoff
                )
        }

        if (nrow(switchAnalyzeRlist\$isoformSwitchAnalysis) == 0) {
            stop(structure(
                class = c('noSwitches', 'error', 'condition'),
                list(
                    message = 'No isoform switches were identified with the current cutoffs.',
                    call = NULL,
                    switchList = switchAnalyzeRlist
                )
            ))
        }
    }


    # Predict ORF

    if ( is.null(switchAnalyzeRlist\$orfAnalysis) ) {

        # Add known annoation

        switchAnalyzeRlist <- addORFfromGTF(
            switchAnalyzeRlist = switchAnalyzeRlist,
            pathToGTF = pathToGTF,
            quiet = TRUE
        )

        # Predict novel once (if any are missing)

        if ( any( switchAnalyzeRlist\$orfAnalysis\$orf_origin == 'not_annotated_yet' )) {
            switchAnalyzeRlist <- analyzeNovelIsoformORF(
                switchAnalyzeRlist = switchAnalyzeRlist,
                analysisAllIsoformsWithoutORF = TRUE,
            )

        }

    }

    # Extract and write sequences

    switchAnalyzeRlist <- extractSequence(
        switchAnalyzeRlist = switchAnalyzeRlist,
        extractNTseq = TRUE,
        extractAAseq = TRUE,
        addToSwitchAnalyzeRlist = TRUE,
        writeToFile = FALSE,
        pathToOutput = pathToOutput,
        quiet = TRUE,
        alpha = alpha,
        dIFcutoff = dIFcutoff
    )

    return(switchAnalyzeRlist)
}

isoformSwitchAnalysisPart2 <- function(

    # Core arguments

    switchAnalyzeRlist,

    # Analysis and output arguments

    pathToOutput = NULL,

    # Other arguments

    alpha = NULL,
    dIFcutoff = NULL

) {

    # Predict intron retentions

    switchAnalyzeRlist <-
        analyzeAlternativeSplicing(
            switchAnalyzeRlist = switchAnalyzeRlist,
            quiet = TRUE,
            alpha = alpha,
            dIFcutoff = dIFcutoff
        )

    # Predict functional consequences

    switchAnalyzeRlist <-
        analyzeSwitchConsequences(
            switchAnalyzeRlist = switchAnalyzeRlist,
            consequencesToAnalyze = c('intron_retention', 'ORF_seq_similarity', 'NMD_status'),
            quiet = TRUE,
            alpha = alpha,
            dIFcutoff = dIFcutoff
        )

    # Make isoform switch plots

    switchPlotTopSwitches(
        switchAnalyzeRlist = switchAnalyzeRlist,
        n = Inf,
        pathToOutput = pathToOutput,
        filterForConsequences = TRUE,
        splitFunctionalConsequences = FALSE,
        quiet = TRUE,
        alpha = alpha,
        dIFcutoff = dIFcutoff
    )

    # Make overall consequences

    pdf(
        file = file.path(pathToOutput, 'common_switch_consequences.pdf'),
        width = 10,
        height = 7
    )
    print(
        extractConsequenceSummary(
            switchAnalyzeRlist = switchAnalyzeRlist,
            plot = TRUE,
            returnResult = FALSE,
            alpha = alpha,
            dIFcutoff = dIFcutoff
        )
    )
    dev.off()

    return(switchAnalyzeRlist)
}

isoformSwitchAnalysisCombined <- function(

    # Core arguments

    switchAnalyzeRlist,

    # Annotation arguments

    pathToGTF = NULL,

    # Analysis and output arguments

    pathToOutput = NULL,

    # Other arguments

    alpha = NULL,
    dIFcutoff = NULL
) {

    # Run part 1

    switchAnalyzeRlist <-
        isoformSwitchAnalysisPart1(
            switchAnalyzeRlist = switchAnalyzeRlist,
            pathToOutput = pathToOutput,
            pathToGTF = pathToGTF,
            alpha = alpha,
            dIFcutoff = dIFcutoff
        )

    # Run part 2 without annoation

    switchAnalyzeRlist <-
        isoformSwitchAnalysisPart2(
            switchAnalyzeRlist = switchAnalyzeRlist,
            pathToOutput = pathToOutput,
            alpha = alpha,
            dIFcutoff = dIFcutoff
        )

    return(switchAnalyzeRlist)
}


# Create the output directory

dir.create(pathToOutput, showWarnings = FALSE)


# Build the design data frame of the samples of the two conditions. The design file holds
# the sample and the condition and then any blocking variables, which IsoformSwitchAnalyzeR
# takes as covariates

design <- read.csv(samplesheet, check.names = FALSE, colClasses = "character", na.strings = character(0))

blocking_columns <- if (nchar(blocking) > 0) strsplit(blocking, ";")[[1]] else character(0)

missing_columns <- setdiff(blocking_columns, colnames(design))

if (length(missing_columns) > 0) {

    stop(paste0("Blocking columns missing from the samplesheet: ", paste(missing_columns, collapse = ", ")))

}

design <- design[, c("sample", "condition", blocking_columns), drop = FALSE]

design <- design[design[["condition"]] %in% c(reference, target), , drop = FALSE]

for (condition in c(reference, target)) {

    if (!any(design[["condition"]] == condition)) {

        stop(paste0("Condition '", condition, "' has no sample in the samplesheet"))

    }

}

colnames(design)[1] <- "sampleID"

# The switch test builds a formula from the covariate names, so they must be syntactic

colnames(design) <- make.names(colnames(design), unique = TRUE)

# The switch test needs a full rank design. A blocking column that adds nothing beyond the
# condition and the blocking columns before it (a donor nested in a batch, a batch that
# coincides with the condition) is dropped. The condition is never dropped

model_matrix <- model.matrix(~ condition, data = data.frame(condition = factor(design[["condition"]])))

redundant <- character(0)

for (column in colnames(design)[-(1:2)]) {

    levels_in_column <- unique(design[[column]])

    candidate <- if (length(levels_in_column) > 1) {
        cbind(model_matrix, model.matrix(~ value, data = data.frame(value = factor(design[[column]])))[, -1, drop = FALSE])
    } else {
        NULL
    }

    if (is.null(candidate) || qr(candidate)\$rank < ncol(candidate)) {
        redundant <- c(redundant, column)
    } else {
        model_matrix <- candidate
    }

}

if (length(redundant) > 0) {

    warning(paste0(
        "Dropping blocking columns that are linearly dependent on the condition and the earlier blocking columns: ",
        paste(redundant, collapse = ", ")
    ))

    design <- design[, !(colnames(design) %in% redundant), drop = FALSE]

}

# The design, as the switch test receives it

print(design, row.names = FALSE)


# Load the Salmon output of the samples of the contrast only, so that the abundances are
# normalised across the tested samples

quant_files <- setNames(file.path(salmon_output, design[["sampleID"]], "quant.sf"), design[["sampleID"]])

missing_samples <- names(quant_files)[!file.exists(quant_files)]

if (length(missing_samples) > 0) {

    stop(paste0("Samples with no Salmon quantification: ", paste(missing_samples, collapse = ", ")))

}

salmonQuant <- importIsoformExpression(
    sampleVector = quant_files,
    ignoreAfterPeriod = ignore_tx_version,
    showProgress = FALSE,
    quiet = TRUE
)


# IsoformSwitchAnalyzeR reports condition_2 minus condition_1, so the reference goes
# first to give target minus reference

contrasts <- data.frame(condition_1 = reference, condition_2 = target)


# Build swtich list

SwitchList <- importRdata(
    isoformCountMatrix   = salmonQuant\$counts,
    isoformRepExpression = salmonQuant\$abundance,
    designMatrix         = design,
    isoformExonAnnoation = gtf,
    isoformNtFasta       = transcript_sequences,
    comparisonsToMake    = contrasts,
    ignoreAfterPeriod    = ignore_tx_version,
    showProgress = FALSE,
    quiet = TRUE
)


write_results <- function(switch_list) {

    write.csv(extractSwitchSummary(
        switch_list,
        filterForConsequences = FALSE
        ),
        "isoformswitchanalyzer_summary.csv"
    )

    write.csv(switch_list\$isoformFeatures, "isoformswitchanalyzer_isoformfeatures.csv")
}

tryCatch({

    # Run IsoromSwitchAnalyzR

    SwitchList <- isoformSwitchAnalysisCombined(
        SwitchList,
        pathToGTF = gtf,
        pathToOutput = pathToOutput,
        alpha = alpha,
        dIFcutoff = dIFcutoff
    )

    write_results(SwitchList)

}, noSwitches = function(e) {

    # The test ran and found nothing: report the tested isoforms with no switches

    SwitchList <<- e\$switchList

    write_results(SwitchList)

}, error = function(e) {


    # If an error occurs, write message into summary no index

    write.csv(data.frame(message = conditionMessage(e)),
        "isoformswitchanalyzer_summary.csv",
        row.names = FALSE
    )

    # Write blank isoformFeatures

    write.csv(data.frame(),
        "isoformswitchanalyzer_isoformfeatures.csv",
        row.names = FALSE
    )
})


# Save SwitchList object

saveRDS(SwitchList, "switchlist.rds")


# Save the software versions to disk

writeLines(
    c(
        '"${task.process}":',
        paste0("    r-base: ", paste(R.version[["major"]], R.version[["minor"]], sep = ".")),
        paste0("    bioconductor-isoformswitchanalyzer: ", as.character(packageVersion("IsoformSwitchAnalyzeR")))
    ),
    "versions.yml"
)


# Print session information

citation("IsoformSwitchAnalyzeR")

sessionInfo()
