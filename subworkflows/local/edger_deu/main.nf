//
// edgeR DEU subworkflow
//

include { SUBREAD_FLATTENGTF      } from '../../../modules/local/subread/flattengtf'
include { SUBREAD_FEATURECOUNTS   } from '../../../modules/nf-core/subread/featurecounts'
include { CSVTK_JOIN              } from '../../../modules/nf-core/csvtk/join'
include { EDGER_DIFFSPLICE        } from '../../../modules/nf-core/edger/diffsplice'
include { GENEANNOTATION_ANNOTATE } from '../../../modules/local/geneannotation/annotate'

workflow EDGER_DEU {
    take:
    gtf                // channel: path(gtf)
    ch_genome_bam      // channel: [ val(meta), path(bam) ]
    ch_contrastsheet   // channel: [ contrast:, treatment:, control:, blocking: (when set) ], the parsed contrasts
    ch_blocking_values // channel: [ sample: [ column: value ] ], the blocking variables of the contrasts
    ch_gene_annotation // channel: [ val(meta), path(tsv) ], the gene annotation table, as a value channel

    main:

    //
    // MODULE: SUBREAD_FLATTENGTF
    //

    SUBREAD_FLATTENGTF(gtf.map { file -> [[id: file.baseName], file] })

    //
    // MODULE: SUBREAD_FEATURECOUNTS
    //

    // Counted one sample at a time, so that each sample is counted with its own
    // strandedness and pairing
    ch_feature_counts = ch_genome_bam.combine(SUBREAD_FLATTENGTF.out.saf.map { _meta, saf -> saf })

    SUBREAD_FEATURECOUNTS(ch_feature_counts)

    //
    // MODULE: CSVTK_JOIN
    //

    CSVTK_JOIN(
        SUBREAD_FEATURECOUNTS.out.counts
            .map { _meta, counts -> counts }
            .toSortedList { a, b -> a.name <=> b.name }
            .map { counts -> [[id: 'edger_exon'], counts] }
    )

    // featureCounts names each count column after its BAM file, `<id><suffix>`. EDGER_DIFFSPLICE
    // removes that suffix (`--count_col_suffix`, taken from its meta map), so the sample sheet
    // and the edgeR objects use the sample ids
    ch_count_col_suffix = ch_genome_bam
        .map { meta, bam ->
            if (!bam.name.startsWith(meta.id)) {
                error("The BAM file ${bam.name} of sample '${meta.id}' does not start with the sample id, so the edgeR count columns cannot be matched to the samples.")
            }
            return bam.name.substring(meta.id.length())
        }
        .unique()
        .toList()
        .map { suffixes ->
            if (suffixes.size() != 1) {
                error("The BAM files have different name endings (${suffixes.join(', ')}), so the edgeR count columns cannot be matched to the samples.")
            }
            return suffixes[0]
        }

    // The sample sheet maps the sample ids to the conditions and the blocking variables of
    // all contrasts
    ch_edger_samplesheet = ch_genome_bam
        .toSortedList { a, b -> a[0].id <=> b[0].id }
        .map { samples -> [samples] }
        .combine(ch_blocking_values)
        .map { samples, blocking_values ->
            def columns = blocking_values.values().collectMany { values -> values.keySet() }.unique()
            def lines = [(['sample', 'condition'] + columns).join(',')]
            samples.each { meta, _bam ->
                lines << ([meta.id, meta.condition] + columns.collect { column -> blocking_values[meta.id][column] }).join(',')
            }
            lines.join('\n') + '\n'
        }
        .collectFile(name: 'edger_samplesheet.csv')
        .map { samplesheet -> [[id: 'edger_exon'], samplesheet] }

    //
    // MODULE: EDGER_DIFFSPLICE
    //

    ch_diffsplice_input = ch_contrastsheet
        .combine(ch_edger_samplesheet.join(CSVTK_JOIN.out.out_file))
        .combine(ch_count_col_suffix)
        .multiMap { row, _meta, samplesheet, counts, count_col_suffix ->
            def meta = [id: row.contrast, count_col_suffix: count_col_suffix]
            if (row.blocking) {
                meta.blocking = row.blocking
            }
            contrast: [meta, 'condition', row.control, row.treatment, '', '']
            counts: [meta, samplesheet, counts]
        }

    EDGER_DIFFSPLICE(
        ch_diffsplice_input.contrast,
        ch_diffsplice_input.counts,
    )

    //
    // MODULE: Copies of the edgeR tables with the gene names
    //

    GENEANNOTATION_ANNOTATE(
        EDGER_DIFFSPLICE.out.expression.mix(EDGER_DIFFSPLICE.out.results, EDGER_DIFFSPLICE.out.simes, EDGER_DIFFSPLICE.out.gene),
        ch_gene_annotation,
        'Geneid',
    )

    emit:
    featureCounts_counts  = SUBREAD_FEATURECOUNTS.out.counts   // channel: [ val(meta), path(counts) ]
    featureCounts_summary = SUBREAD_FEATURECOUNTS.out.summary  // channel: [ val(meta), path(summary) ]
    counts                = CSVTK_JOIN.out.out_file            // channel: [ val(meta), path(tsv) ], the counts of all samples
    expression            = EDGER_DIFFSPLICE.out.expression    // channel: [ val(meta), path(tsv) ], feature-level differential expression per contrast
    results               = EDGER_DIFFSPLICE.out.results       // channel: [ val(meta), path(tsv) ], feature-level results per contrast
    simes                 = EDGER_DIFFSPLICE.out.simes         // channel: [ val(meta), path(tsv) ], gene-level Simes results per contrast
    gene                  = EDGER_DIFFSPLICE.out.gene          // channel: [ val(meta), path(tsv) ], gene-level test results per contrast
    plots                 = EDGER_DIFFSPLICE.out.plots         // channel: [ val(meta), path(pdf) ]
    bcv_plot              = EDGER_DIFFSPLICE.out.bcv_plot      // channel: [ val(meta), path(png) ]
    rdata                 = EDGER_DIFFSPLICE.out.rdata         // channel: [ val(meta), path(rds) ], the DGEGLM object
    lrt                   = EDGER_DIFFSPLICE.out.lrt           // channel: [ val(meta), path(rds) ], the DGELRT object of diffSpliceDGE
    annotated             = GENEANNOTATION_ANNOTATE.out.annotated // channel: [ val(meta), path(tsv) ], one table per item
}
