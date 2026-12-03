process SUPPA2QC {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/cc/cc3cf84643b37e4dc85ab403a4fe35503eeba6e0517cb89fc495557f19eb70c5/data'
        : 'community.wave.seqera.io/library/r-base:4.6.1--6b3d11d3288917a6'}"

    input:
    // SUPPA2 local event PSI, the transcript TPM it was computed from, and the events (.ioe)
    tuple val(meta), path(psi), path(tpm), path(ioe)

    output:
    tuple val(meta), path("*.psi_pca.tsv")         , emit: pca     , optional: true
    tuple val(meta), path("*.psi_pca_variance.tsv"), emit: variance, optional: true
    tuple val(meta), path("*.psi_pca_loadings.tsv"), emit: loadings, optional: true
    // An Rscript template can't use an eval output, so the script writes its versions.yml
    path "versions.yml"                            , emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // The template reads task.ext.args itself, and sees prefix only when it is declared without def
    prefix = task.ext.prefix ?: "${meta.id}"
    template 'psi_pca.R'

    stub:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo $args

    touch ${prefix}.psi_pca.tsv
    touch ${prefix}.psi_pca_variance.tsv
    touch ${prefix}.psi_pca_loadings.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-base: \$(R --version 2>&1 | head -n 1 | sed 's/^.*version //; s/ .*\$//')
        psichomics: "1.38.1"
    END_VERSIONS
    """
}
