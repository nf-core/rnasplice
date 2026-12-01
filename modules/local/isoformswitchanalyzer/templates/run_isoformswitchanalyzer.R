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

contrastsheet <- '$contrastsheet'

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
            stop('No isoform switches were identified with the current cutoffs.')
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


# Load Salmon output

salmonQuant <- importIsoformExpression(
    parentDir = salmon_output,
    ignoreAfterPeriod = ignore_tx_version,
    showProgress = FALSE,
    quiet = TRUE
)


# Build desing data frame

design <- read.csv(samplesheet, check.names = FALSE)

design <- design[, c("sample", "condition"), drop = FALSE]

# A sample sequenced in several runs has one samplesheet row per run

design <- design[!duplicated(design[["sample"]]), , drop = FALSE]

colnames(design) <- c("sampleID", "condition")


# Build contrasts data frame

if (file.exists(contrastsheet)) {

    contrasts <- read.csv(contrastsheet, check.names = FALSE)

    # IsoformSwitchAnalyzeR reports condition_2 minus condition_1, so the control goes
    # first to give treatment minus control

    contrasts <- contrasts[, c("control", "treatment"), drop = FALSE]

    colnames(contrasts) <- c("condition_1", "condition_2")

} else {

    contrasts <- NULL

}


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


tryCatch({

    # Run IsoromSwitchAnalyzR

    SwitchList <- isoformSwitchAnalysisCombined(
        SwitchList,
        pathToGTF = gtf,
        pathToOutput = pathToOutput,
        alpha = alpha,
        dIFcutoff = dIFcutoff
    )


    # Save summary

    write.csv(extractSwitchSummary(
        SwitchList,
        filterForConsequences = FALSE
        ),
        "isoformswitchanalyzer_summary.csv"
    )

    # Save isoformFeatures as csv

    write.csv(SwitchList\$isoformFeatures, "isoformswitchanalyzer_isoformfeatures.csv")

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
