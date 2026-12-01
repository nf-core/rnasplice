process DRIMSEQ_DMFILTER {
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/5f/5f7f242a9ec536ebc586ebbe2b39f6f05ea837ff00f1bfab94afcb7673ee352d/data'
        : 'community.wave.seqera.io/library/bioconductor-drimseq_bioconductor-summarizedexperiment_r-base:fc6eeb66dbc0572e'}"

    input:
    path se                // path: tximport transcript SummarizedExperiment (*.transcript.SummarizedExperiment.rds)
    path tx2gene           // path: transcript to gene table the counts were made with, transcript IDs in the first column

    output:
    path "dmDSdata.rds", emit: drimseq_dataset_rds
    path "samples.tsv" , emit: drimseq_samples_tsv
    path "counts.tsv"  , emit: drimseq_counts_tsv
    path "versions.yml", topic: versions, emit: versions_drimseq

    when:
    task.ext.when == null || task.ext.when

    script:
    template 'run_drimseq_filter.R'

    stub:
    def args = task.ext.args ?: ''
    """
    echo ${args}

    touch dmDSdata.rds
    touch samples.tsv
    touch counts.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-base: \$(R --version 2>&1 | head -n 1 | sed 's/^.*version //; s/ .*\$//')
        bioconductor-drimseq: \$(Rscript -e "library(DRIMSeq); cat(as.character(packageVersion('DRIMSeq')))")
    END_VERSIONS
    """
}
