//
// rMATS differential splicing analysis
//

include { RMATS_PREP } from '../../../modules/nf-core/rmats/prep'

include { CREATEBAMLIST } from '../../../modules/local/createbamlist'
include { RMATS_POST } from '../../../modules/local/rmats/post'
include { pairSamplesByBlocking } from '../utils_nfcore_rnasplice_pipeline'

workflow RMATS {
    take:
    ch_samples // channel: [ val(sample_id), val(condition) ], in samplesheet order
    ch_contrastsheet // channel: [ contrast:, treatment:, control:, blocking: (when set) ]
    ch_design_rows // channel: [ sample: [ column: value ] ], the design row of each sample, with its condition and the blocking variables of the contrasts
    ch_bam // channel: [ val(meta), path(bam) ], meta.condition is required
    ch_gtf // channel: [ val(meta), path(gtf) ]
    rmats_read_len // value channel: val(read_length), --readLength of both rMATS steps
    rmats_paired_stats // boolean: pair the treatment and control samples of every contrast by their position

    main:

    //
    // MODULE: RMATS_PREP
    //

    // The prep step reads each BAM file once, whatever the number of contrasts it takes
    // part in, and records it in a `.rmats` file under the BAM file name
    RMATS_PREP(
        ch_bam,
        ch_gtf,
        rmats_read_len,
    )

    //
    // Sample ids grouped by condition, in samplesheet order, which is what the paired
    // model pairs treatment and control samples by. This is the only view of the
    // samplesheet rMATS needs: how many conditions there are, and the order of the
    // samples within each of them.
    //
    ch_condition_samples = ch_samples
        .toList()
        .map { rows ->
            def by_condition = [:]
            rows.each { sample_id, condition ->
                def ids = by_condition.computeIfAbsent(condition) { [] }
                if (!ids.contains(sample_id)) {
                    ids << sample_id
                }
            }
            return by_condition
        }

    //
    // The samples of each rMATS run: [ contrast, cond1, ids1, cond2, ids2, paired ]
    //

    // With one condition there is nothing to contrast, so it is profiled on its own and
    // the second condition stays empty
    ch_single_samples = ch_condition_samples.flatMap { by_condition ->
        by_condition.size() == 1
            ? by_condition.collect { condition, ids -> ["${condition}_profiling".toString(), condition, ids, '', [], rmats_paired_stats] }
            : []
    }

    // The contrastsheet only makes sense with more than one condition, so its rows are
    // dropped in single condition mode
    ch_contrast_samples = ch_contrastsheet
        .combine(ch_condition_samples)
        .filter { _row, by_condition -> by_condition.size() > 1 }
        .combine(ch_design_rows)
        .map { row, by_condition, design_rows ->
            [row.treatment, row.control].each { condition ->
                if (!by_condition.containsKey(condition)) {
                    error("rMATS contrast '${row.contrast}': condition '${condition}' has no sample in the samplesheet")
                }
            }
            def ids1 = by_condition[row.treatment]
            def ids2 = by_condition[row.control]
            def paired = rmats_paired_stats

            // rMATS has no covariates, but a blocking variable that pairs the samples selects
            // its paired model, which matches them by position, so they go in that order
            if (row.blocking) {
                def pairing = pairSamplesByBlocking(row.blocking, ids1, ids2, design_rows)
                if (pairing) {
                    ids1 = pairing.ids1
                    ids2 = pairing.ids2
                    paired = true
                } else {
                    log.warn("rMATS contrast '${row.contrast}': the blocking variables '${row.blocking}' do not pair each ${row.treatment} sample with one ${row.control} sample, so rMATS ${paired ? 'pairs the samples by their order in the samplesheet' : 'ignores them'}")
                }
            }

            // The paired model matches the n-th treatment sample with the n-th control one
            if (paired && ids1.size() != ids2.size()) {
                error("Paired rMATS contrast '${row.contrast}': unequal sample counts, ${row.treatment}: ${ids1}, ${row.control}: ${ids2}. Each treatment sample needs a control counterpart.")
            }
            return [row.contrast, row.treatment, ids1, row.control, ids2, paired]
        }

    // Exactly one of the two is populated, so rMATS runs off a single set of tuples
    // whichever mode the samplesheet puts it in
    ch_run_samples = ch_single_samples.mix(ch_contrast_samples)

    // One entry per sample of a run: [ sample_id, run key ]. The run key is a groupKey holding
    // the contrast and the number of samples of the run, which lets `groupTuple` release a
    // run as soon as its own samples are ready
    ch_run_sample_index = ch_run_samples.flatMap { contrast, _cond1, ids1, _cond2, ids2, _paired ->
        def run_key = groupKey(contrast, ids1.size() + ids2.size())
        return (ids1 + ids2).collect { sample_id -> [sample_id, run_key] }
    }

    //
    // MODULE: CREATEBAMLIST
    //

    // The BAM file of every sample of a run, by sample id, which the bam lists put in the
    // order of the sample ids of each condition
    ch_run_bams = ch_run_sample_index
        .combine(ch_bam.map { meta, bam -> [meta.id, bam] }, by: 0)
        .map { sample_id, run_key, bam -> [run_key, [sample_id, bam]] }
        .groupTuple()
        .map { run_key, entries -> [run_key.getGroupTarget(), entries.collectEntries { sample_id, bam -> [sample_id, bam] }] }

    ch_bamlist_input = ch_run_samples
        .join(ch_run_bams, by: 0)
        .map { contrast, cond1, ids1, cond2, ids2, paired, bams ->
            [contrast, paired, cond1, ids1, ids1.collect { sample_id -> bams[sample_id] }, cond2, ids2, ids2.collect { sample_id -> bams[sample_id] }]
        }

    CREATEBAMLIST(
        ch_bamlist_input
    )

    //
    // MODULE: RMATS_POST
    //

    // The post step of a run takes the `.rmats` files of every sample in its bam lists.
    // The bam lists carry the BAM file names, which is what rMATS matches the `.rmats`
    // files by, so the samples of a run are looked up by sample id here
    ch_run_rmats = ch_run_sample_index
        .combine(RMATS_PREP.out.rmats.map { meta, rmats -> [meta.id, rmats] }, by: 0)
        .map { _sample_id, run_key, rmats -> [run_key, rmats] }
        .groupTuple()
        .map { run_key, rmats -> [run_key.getGroupTarget(), rmats] }

    // CREATEBAMLIST only writes the second bam list when there is a second condition,
    // so a single condition run joins with no bam list 2. It has to become an empty list
    // rather than an empty string, which a `path` input rejects
    ch_post_input = ch_run_samples
        .join(CREATEBAMLIST.out.bam_list1, by: 0)
        .join(CREATEBAMLIST.out.bam_list2, by: 0, remainder: true)
        .join(ch_run_rmats, by: 0)
        .map { contrast, cond1, _ids1, cond2, _ids2, paired, bam_list1, bam_list2, rmats ->
            // A single condition run has no control, so its meta map has no control key
            def meta = cond2 ? [id: contrast, treatment: cond1, control: cond2, paired: paired] : [id: contrast, treatment: cond1, paired: paired]
            // Sorted so that the task hash does not depend on the order the prep tasks
            // finished in
            [meta, rmats.sort { rmats_file -> rmats_file.name }, bam_list1, bam_list2 ?: []]
        }

    RMATS_POST(
        ch_post_input,
        ch_gtf,
        rmats_read_len,
    )

    emit:
    rmats = RMATS_PREP.out.rmats // channel: [ val(meta), path(rmats) ]
    read_outcomes = RMATS_PREP.out.read_outcomes // channel: [ val(meta), path(txt) ]
    bam_list1 = CREATEBAMLIST.out.bam_list1 // channel: [ val(contrast), path(txt) ]
    bam_list2 = CREATEBAMLIST.out.bam_list2 // channel: [ val(contrast), path(txt) ]
    samples = CREATEBAMLIST.out.samples // channel: [ val(contrast), path(tsv) ]
    mats = RMATS_POST.out.mats // channel: [ val(meta), [ path(txt) ] ]
    from_gtf = RMATS_POST.out.from_gtf // channel: [ val(meta), [ path(txt) ] ]
    raw_input = RMATS_POST.out.raw_input // channel: [ val(meta), [ path(txt) ] ]
    summary = RMATS_POST.out.summary // channel: [ val(meta), path(txt) ]
    post_log = RMATS_POST.out.log // channel: [ val(meta), path(log) ]
}
