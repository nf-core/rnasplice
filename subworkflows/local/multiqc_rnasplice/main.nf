//
// MultiQC report assembly for nf-core/rnasplice
//

include { CUSTOM_SPLICINGSUMMARY } from '../../../modules/local/custom/splicingsummary'
include { MULTIQC                } from '../../../modules/nf-core/multiqc'
include { paramsSummaryMap       } from 'plugin/nf-schema'
include { paramsSummaryMultiqc   } from 'plugin/nf-core-utils'
include { methodsDescriptionText } from '../utils_nfcore_rnasplice_pipeline'
include { toolCitations          } from '../utils_nfcore_rnasplice_pipeline'

workflow MULTIQC_RNASPLICE {

    take:
    ch_multiqc_files             // channel: [ val(meta), path(file) or [ path(files) ] ], the outputs MultiQC modules read as they are
    ch_fail_trimming_tsv         // channel: val(tsv), the samples that failed the trimmed reads threshold
    ch_strand_check_tsv          // channel: val(tsv), the strand check of each sample
    ch_fastq_meta                // channel: val(meta), one per sample given as FASTQ files
    ch_leafcutter_strand_summary // channel: [ val(meta), path(tsv) ], unstranded samples only
    ch_rmats_read_outcomes       // channel: [ val(meta), path(txt) ]
    ch_rmats_summary             // channel: [ val(meta), path(txt) ], meta.id is the contrast
    ch_splicing_results          // channel: [ val(label), path(result) ], label: [ kind, route, id ], see CUSTOM_SPLICINGSUMMARY
    ch_collated_versions         // channel: path(versions.yml)
    multiqc_config               // string: path to a custom MultiQC config, or null
    multiqc_logo                 // string: path to a custom logo, or null
    multiqc_methods_description  // string: path to a custom methods description, or null

    main:

    def ch_workflow_summary = channel
        .value(paramsSummaryMultiqc(paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")))
        .collectFile(name: 'workflow_summary_mqc.yaml')

    def ch_methods_description_template = multiqc_methods_description
        ? file(multiqc_methods_description, checkIfExists: true)
        : file("${projectDir}/assets/methods_description_template.yml", checkIfExists: true)
    // The methods section cites the tools that ran
    def meta_yml_paths = files("${projectDir}/modules/**/meta.yml").collect { meta_yml -> meta_yml.toString() }.sort()
    def ch_methods_description = channel.topic('versions')
        .toList()
        .map { versions -> methodsDescriptionText(ch_methods_description_template, toolCitations(versions, meta_yml_paths, ['multiqc'])) }
        .collectFile(name: 'methods_description_mqc.yaml', sort: true)

    // Every contrast writes a `summary.txt`, and MultiQC names it after its file
    def ch_rmats = ch_rmats_read_outcomes
        .map { _meta, txt -> txt }
        .mix(ch_rmats_summary.collectFile { meta, summary -> ["${meta.id}_summary.txt", summary] })

    // Sorted so that a resumed run finds the cached task
    CUSTOM_SPLICINGSUMMARY(
        ch_splicing_results
            .mix(ch_leafcutter_strand_summary.map { meta, summary -> [[kind: 'leafcutter_strands', route: '', id: meta.id], summary] })
            .toSortedList { a, b -> a[0].toString() <=> b[0].toString() ?: a[1].name <=> b[1].name }
            .filter { results -> results }
            .map { results -> [[id: 'splicing_summary'], results.collect { label, _result -> label }, results.collect { _label, result -> result }] },
        file("${projectDir}/assets/multiqc_splicing_sections.yml", checkIfExists: true),
    )

    // FastQC and Trim Galore report each read of a paired-end sample apart, as `<id>_1` and
    // `<id>_2`, and General Stats groups them under the sample
    def ch_sample_merge_config = ch_fastq_meta
        .map { meta -> [meta.id as String, meta.single_end as boolean] }
        .toSortedList { a, b -> a[0] <=> b[0] }
        .map { samples ->
            def paired = samples.findAll { _id, single_end -> !single_end }.collect { id, _single_end -> id }
            multiqcSampleMergeYaml(paired, samples.collect { id, _single_end -> id })
        }
        .collectFile(name: 'multiqc_sample_merge.yml')

    def ch_files = ch_multiqc_files
        .map { _meta, files -> files }
        .mix(ch_fail_trimming_tsv.collectFile(name: 'fail_trimmed_samples_mqc.tsv'))
        .mix(ch_strand_check_tsv.collectFile(name: 'fail_strand_check_mqc.tsv'))
        .mix(ch_rmats)
        .mix(CUSTOM_SPLICINGSUMMARY.out.sections.map { _meta, sections -> sections })
        .mix(ch_workflow_summary)
        .mix(ch_methods_description)
        .mix(ch_collated_versions)

    // A custom config is applied on top of the pipeline's, and the sample merge config last
    MULTIQC(
        ch_files.flatten().collect().map { files -> [files] }
            .combine(ch_sample_merge_config)
            .map { files, merge_config ->
                def configs = [file("${projectDir}/assets/multiqc_config.yml", checkIfExists: true)]
                if (multiqc_config) {
                    configs << file(multiqc_config, checkIfExists: true)
                }
                configs << merge_config
                [[id: 'rnasplice'], files, configs, multiqc_logo ? file(multiqc_logo, checkIfExists: true) : [], [], []]
            }
    )

    emit:
    report = MULTIQC.out.report.map { _meta, report -> [report] }.toList() // channel: [ path(multiqc_report.html) ]
    data   = MULTIQC.out.data.map { _meta, data -> data }                  // channel: path(multiqc_data)
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// MultiQC `table_sample_merge` config that groups `<id>_1` and `<id>_2` under each paired-end
// sample. A sample whose `<id>_1` or `<id>_2` is the ID of another sample is left out, as
// MultiQC would merge that sample's own rows into it. The lookbehind is fixed-length, so each
// ID gets its own pattern, escaped for a regex in a single-quoted YAML string
//
def multiqcSampleMergeYaml(paired_ids, all_ids) {
    def ids = paired_ids.findAll { id -> !([id + "_1", id + "_2"].any { read -> read in all_ids }) }
    if (!ids) {
        return 'table_sample_merge: {}\n'
    }
    def read1 = ids.collect { id -> multiqcSampleMergePattern(id, 1) }.join('\n')
    def read2 = ids.collect { id -> multiqcSampleMergePattern(id, 2) }.join('\n')
    return "table_sample_merge:\n  \"Read 1\":\n${read1}\n  \"Read 2\":\n${read2}\n"
}

def multiqcSampleMergePattern(id, read) {
    def escaped = id.replaceAll(/[\\^$.|?*+()\[\]{}\/]/) { m -> "\\${m[0]}" }.replace("'", "''")
    return "    - type: regex\n      pattern: '(?<=^${escaped})_${read}\$'"
}
