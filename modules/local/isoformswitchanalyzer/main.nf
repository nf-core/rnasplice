process ISOFORMSWITCHANALYZER {
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/c5/c5dc4e54fdd4387ec788d763a80f73691870d1ba9451e5d7518f1f8d0499ffcf/data'
        : 'community.wave.seqera.io/library/bioconductor-isoformswitchanalyzer_r-mass:93f7b7863f699086'}"

    input:
    tuple val(meta), val(reference), val(target) // meta: [ id: contrast, blocking: semicolon separated samplesheet columns (when set) ]
    path samplesheet            // path: /path/to/design.csv, the condition and blocking variables of each sample
    path salmon_output          // path: one Salmon quant directory per sample
    path gtf                    // path: /path/to/genes.gtf
    path transcript_sequences   // path: /path/to/transcripts.fa (isoform nucleotide sequences)
    val  alpha                  // val:  FDR cutoff for the isoform switch test
    val  dIF                    // val:  minimum absolute difference in isoform fraction

    output:
    tuple val(meta), path("isoformswitchanalyzer_summary.csv")        , emit: isoformswitchanalyzer_summary
    tuple val(meta), path("isoformswitchanalyzer_isoformfeatures.csv"), emit: isoformswitchanalyzer_isoformFeatures
    tuple val(meta), path("switchlist.rds")                           , emit: switchlist_rds
    tuple val(meta), path("results")                                  , emit: results
    path "versions.yml"                             , topic: versions, emit: versions_isoformswitchanalyzer

    when:
    task.ext.when == null || task.ext.when

    script:
    template 'run_isoformswitchanalyzer.R'

    stub:
    def args = task.ext.args ?: ''
    """
    echo ${args}

    mkdir -p results
    touch isoformswitchanalyzer_summary.csv
    touch isoformswitchanalyzer_isoformfeatures.csv
    touch switchlist.rds

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-base: \$(R --version 2>&1 | head -n 1 | sed 's/^.*version //; s/ .*\$//')
        bioconductor-isoformswitchanalyzer: \$(Rscript -e "library(IsoformSwitchAnalyzeR); cat(as.character(packageVersion('IsoformSwitchAnalyzeR')))")
    END_VERSIONS
    """
}
