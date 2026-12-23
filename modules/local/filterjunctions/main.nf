process FILTERJUNCTIONS {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/45/459ec0a82535a33befd76060cd9d0acbeb5adef2a6eff3d07b7ee5bccb480cf1/data' :
        'community.wave.seqera.io/library/python:3.14.6--aa65261f82da0547' }"

    input:
    // The SJ.out.tab files of every sample, from the first pass of STAR. They are staged
    // in their own folder, so that they cannot clash with the output file
    tuple val(meta), path(junctions, stageAs: "junctions/*")

    output:
    tuple val(meta), path("${prefix}.sjdb.tsv"), emit: junctions
    tuple val("${task.process}"), val('python'), eval('python3 -c "import platform; print(platform.python_version())"'), topic: versions, emit: versions_python

    when:
    task.ext.when == null || task.ext.when

    script:
    // The filter options, such as --min-samples, come from ext.args in modules.config
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    filter_star_junctions.py \\
        --junctions ${junctions} \\
        --output ${prefix}.sjdb.tsv \\
        ${args}
    """

    stub:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo ${args}

    touch ${prefix}.sjdb.tsv
    """
}
