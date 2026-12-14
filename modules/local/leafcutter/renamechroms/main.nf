process LEAFCUTTER_RENAMECHROMS {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/a1/a125c778baf3865331101a104b60d249ee15fe1dca13bdafd888926cc5490a34/data'
        : 'community.wave.seqera.io/library/gawk:5.3.1--e09efb5dfc4b8156'}"

    input:
    tuple val(meta), path(junc)

    output:
    // The file keeps its name, which leafcutter-cluster takes the sample name from
    tuple val(meta), path("renamed/*.junc"), emit: junc
    tuple val("${task.process}"), val('gawk'), eval("awk -Wversion | sed '1!d; s/.*Awk //; s/,.*//'"), topic: versions, emit: versions_gawk

    when:
    task.ext.when == null || task.ext.when

    script:
    // LeafCutter splits its intron names on `:`, so a `:` in a chromosome name (e.g. the HLA
    // contigs of GRCh38 analysis sets) crashes the clustering. leafcutter-ds prefixes `chr` to
    // every intron name unless the first one contains `chr`, so a genome that mixes both
    // (e.g. GENCODE `chr1` and `GL000009.2`) gets `chrchr1` and loses its genes. Applying both
    // fixes to each name on its own, as LEAFCUTTER_GTFTOEXONS does for the exon table, makes
    // the names safe and the same in the junctions and the exons, whatever comes first
    """
    mkdir renamed
    awk 'BEGIN { FS = OFS = "\\t" } { gsub(/:/, "_", \$1); if (\$1 !~ /chr/) \$1 = "chr" \$1 } 1' \\
        ${junc} \\
        > renamed/${junc.name}
    """

    stub:
    """
    mkdir renamed
    touch renamed/${junc.name}
    """
}
