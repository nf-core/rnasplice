process SUPPATPM {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/d8/d809369ef0dfb6f580ebb812d33e442db2866d73757acc6a490ad9aa1a55ef10/data'
        : 'community.wave.seqera.io/library/coreutils:9.5--e94c8172b8bba3cf'}"

    input:
    tuple val(meta), path(tpm)

    output:
    tuple val(meta), path("${prefix}.txt"), emit: tpm
    tuple val("${task.process}"), val('coreutils'), eval('cut --version 2>&1 | head -1 | cut -d" " -f4'), topic: versions, emit: versions_coreutils

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    // The table is tximeta/tximport's: the transcript ID and the gene ID, then one column per
    // sample. SUPPA reads the first column as transcript IDs only when the header has one field
    // fewer than the rows, so the ID column name is dropped along with the gene column. This
    // relies on exactly those two leading columns
    """
    head -n 1 ${tpm} | cut -f 3- > ${prefix}.txt
    tail -n +2 ${tpm} | cut -f 1,3- >> ${prefix}.txt
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.txt
    """
}
