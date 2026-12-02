process CUSTOM_ISOFORMUSAGEPCA {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/7a/7aa202fe46bc3ec5eb02d21c659ee8d93b1995724712fface3837047691651a2/data':
        'community.wave.seqera.io/library/r-base:4.6.1--e4f1a108384f0df8' }"

    input:
    tuple val(meta), path(tpm) // the transcript TPM table of tximport: tx, gene_id and a column per sample
    path conditions            // a `sample,condition` CSV, to colour the samples by condition

    output:
    tuple val(meta), path("*.isoform_usage_pca.tsv")         , emit: pca     , optional: true
    tuple val(meta), path("*.isoform_usage_pca_variance.tsv"), emit: variance, optional: true
    tuple val(meta), path("*_mqc.json")                      , emit: multiqc , optional: true
    path "versions.yml"                                      , emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    template 'isoform_usage_pca.R'

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.isoform_usage_pca.tsv
    touch ${prefix}.isoform_usage_pca_variance.tsv
    touch ${prefix}.isoform_usage_pca_mqc.json

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-base: \$(R --version 2>&1 | head -n 1 | sed 's/^.*version //; s/ .*\$//')
    END_VERSIONS
    """
}
