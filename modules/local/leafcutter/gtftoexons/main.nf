process LEAFCUTTER_GTFTOEXONS {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/leafcutter:2.0.3--pyhd8ed1ab_0'
        : 'quay.io/biocontainers/leafcutter:2.0.3--pyhd8ed1ab_0'}"

    input:
    tuple val(meta), path(gtf)

    output:
    tuple val(meta), path("*.exons.txt.gz"), emit: exons
    // leafcutter has no option to print its version, so it is read from the Python package
    tuple val("${task.process}"), val('leafcutter'), eval("python -c \"import importlib.metadata as m; print(m.version('leafcutter'))\""), topic: versions, emit: versions_leafcutter

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    // leafcutter-ds prefixes `chr` to every chromosome name unless the first name contains
    // `chr`, and that fails on a large table with numeric names (e.g. GRCh37), which pandas
    // reads with mixed int and str types: https://github.com/leafcutter2/leafcutter-ds/issues/5
    // Prefixing here by the same rule makes leafcutter-ds skip it, and keeps the names as it
    // would write them. Remove once a fixed leafcutter is released.
    """
    leafcutter-gtf-to-exons \\
        ${gtf} \\
        exons.tmp.txt.gz

    gzip -cd exons.tmp.txt.gz \\
        | awk 'BEGIN { FS = OFS = "\\t" } NR == 2 { add = \$1 !~ /chr/ } NR > 1 && add { \$1 = "chr" \$1 } 1' \\
        | gzip > ${prefix}.exons.txt.gz
    rm exons.tmp.txt.gz
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo "" | gzip > ${prefix}.exons.txt.gz
    """
}
