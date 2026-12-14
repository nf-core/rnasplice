/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT LOCAL MODULES/SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { BEDTOOLS_GENOMECOV as BEDTOOLS_GENOMECOV_FORWARD                } from '../modules/nf-core/bedtools/genomecov'
include { BEDTOOLS_GENOMECOV as BEDTOOLS_GENOMECOV_REVERSE                } from '../modules/nf-core/bedtools/genomecov'
include { ISOFORMSWITCHANALYZER                                           } from '../modules/local/isoformswitchanalyzer'
include { GENEANNOTATION_TABLES                                           } from '../modules/local/geneannotation/tables'
include { GFFREAD as GFFREAD_TX2GENE                                      } from '../modules/nf-core/gffread'
include { FASTQ_ALIGN_STAR                                                } from '../subworkflows/nf-core/fastq_align_star'
include { QUANT_TXIMPORT_SUMMARIZEDEXPERIMENT as QUANT_TXIMPORT_SALMON      } from '../subworkflows/nf-core/quant_tximport_summarizedexperiment'
include { QUANT_TXIMPORT_SUMMARIZEDEXPERIMENT as QUANT_TXIMPORT_STAR_SALMON } from '../subworkflows/nf-core/quant_tximport_summarizedexperiment'
include { SUPPATPM as SUPPATPM_SALMON                                     } from '../modules/local/suppatpm'
include { SUPPATPM as SUPPATPM_STAR_SALMON                                } from '../modules/local/suppatpm'
include { UNTAR as UNTAR_SALMON_RESULTS                                   } from '../modules/nf-core/untar'
include { DRIMSEQ_DEXSEQ_DTU as DRIMSEQ_DEXSEQ_DTU_SALMON                 } from '../subworkflows/local/drimseq_dexseq_dtu'
include { DRIMSEQ_DEXSEQ_DTU as DRIMSEQ_DEXSEQ_DTU_STAR_SALMON            } from '../subworkflows/local/drimseq_dexseq_dtu'
include { RMATS                                                           } from '../subworkflows/local/rmats'
include { DEXSEQ_DEU                                                      } from '../subworkflows/local/dexseq_deu'
include { EDGER_DEU                                                       } from '../subworkflows/local/edger_deu'
include { SUPPA as SUPPA_SALMON                                           } from '../subworkflows/local/suppa'
include { SUPPA as SUPPA_STAR_SALMON                                      } from '../subworkflows/local/suppa'
include { VISUALISE_MISO                                                  } from '../subworkflows/local/visualise_miso'
include { LEAFCUTTER                                                      } from '../subworkflows/local/leafcutter'
include { ASPLI                                                           } from '../subworkflows/local/aspli'
include { INFER_STRANDEDNESS                                              } from '../subworkflows/local/infer_strandedness'
include { getInferexperimentStrandedness                                  } from '../subworkflows/local/utils_nfcore_rnasplice_pipeline'
include { getSalmonLibraryTypeStrandedness                                } from '../subworkflows/local/utils_nfcore_rnasplice_pipeline'
include { INFER_STRANDEDNESS_BAM                                          } from '../subworkflows/local/infer_strandedness_bam'

include { rmatsReadError                                                  } from '../subworkflows/local/utils_nfcore_rnasplice_pipeline'
include { rmatsStrandednessError                                          } from '../subworkflows/local/utils_nfcore_rnasplice_pipeline'
include { getSamtoolsStatsMedianReadLength                                } from '../subworkflows/local/utils_nfcore_rnasplice_pipeline'
include { aspliReadError                                                  } from '../subworkflows/local/utils_nfcore_rnasplice_pipeline'
include { multiqcTsvFromList                                              } from '../subworkflows/local/utils_nfcore_rnasplice_pipeline'
include { MULTIQC_RNASPLICE                                               } from '../subworkflows/local/multiqc_rnasplice'
include { SUPPA2QC                                                        } from '../modules/local/suppa2qc'
include { checkBamReferenceSequences                                      } from '../subworkflows/local/utils_nfcore_rnasplice_pipeline'


/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT NF-CORE MODULES/SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { FASTQC                                                          } from '../modules/nf-core/fastqc/main'
include { SALMON_QUANT as SALMON_QUANT_SALMON                             } from '../modules/nf-core/salmon/quant'
include { SALMON_QUANT as SALMON_QUANT_STAR                               } from '../modules/nf-core/salmon/quant'
include { SALMON_QUANT as SALMON_QUANT_STAR_AUTO                          } from '../modules/nf-core/salmon/quant'
include { GFFREAD as GFFREAD_GTF2BED                                      } from '../modules/nf-core/gffread'
include { RSEQC_INFEREXPERIMENT                                           } from '../modules/nf-core/rseqc/inferexperiment'
include { RSEQC_JUNCTIONSATURATION                                        } from '../modules/nf-core/rseqc/junctionsaturation'
include { CAT_FASTQ                                                       } from '../modules/nf-core/cat/fastq'
include { SAMTOOLS_SPLITHEADER as SAMTOOLS_SPLITHEADER_GENOME             } from '../modules/nf-core/samtools/splitheader'
include { SAMTOOLS_SPLITHEADER as SAMTOOLS_SPLITHEADER_TRANSCRIPTOME      } from '../modules/nf-core/samtools/splitheader'
include { FASTQ_FASTQC_UMITOOLS_TRIMGALORE                                } from '../subworkflows/nf-core/fastq_fastqc_umitools_trimgalore'
include { BEDGRAPH_BEDCLIP_BEDGRAPHTOBIGWIG as BEDGRAPH_TO_BIGWIG_FORWARD } from '../subworkflows/nf-core/bedgraph_bedclip_bedgraphtobigwig/main'
include { BEDGRAPH_BEDCLIP_BEDGRAPHTOBIGWIG as BEDGRAPH_TO_BIGWIG_REVERSE } from '../subworkflows/nf-core/bedgraph_bedclip_bedgraphtobigwig/main'
include { BAM_SORT_STATS_SAMTOOLS                                         } from '../subworkflows/nf-core/bam_sort_stats_samtools/main'
include { BAM_SORT_STATS_SAMTOOLS as BAM_SORT_STATS_SAMTOOLS_TRANSCRIPTOME } from '../subworkflows/nf-core/bam_sort_stats_samtools/main'
include { collectVersions                                                 } from 'plugin/nf-core-utils'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow RNASPLICE {
    take:
    ch_samplesheet // channel: [ val(meta), [ fastq ], genome_bam, transcriptome_bam, salmon_results ], the parsed samplesheet, absent inputs null
    ch_samplesheet_file // channel: file(samplesheet), for the processes that read it
    ch_contrastsheet // channel: [ contrast, treatment, control ], the parsed contrasts
    ch_contrastsheet_file // channel: file(contrastsheet), for the processes that read it
    ch_design // channel: path(design.csv), the condition and blocking variables of each sample
    input_routes // map: how each part of the pipeline gets its input, see `getInputRoutes`
    ch_fasta // channel: path of genome fasta
    ch_fai // channel: [ val(meta), path(fai) ], the genome fasta index
    ch_gtf // channel: path of genome gtf
    ch_transcript_fasta // channel: path of transcript fasta
    ch_transcript_fai // channel: [ val(meta), path(fai) ], the transcript fasta index, made for transcriptome BAM input
    ch_dexseq_gff
    ch_salmon_index // channel: path of salmon index
    ch_star_index // channel: path of star index
    ch_suppa_tpm
    ch_chrom_sizes
    multiqc_config // parameter value pass-through
    multiqc_logo // parameter value pass-through
    multiqc_methods_description // parameter value pass-through
    outdir

    main:

    def ch_multiqc_files = channel.empty()
    def pass_trimmed_reads = [:]
    def ch_rseqc_txt = channel.empty()
    def ch_junction_saturation = channel.empty()
    def ch_leafcutter_strand_summary = channel.empty()
    def ch_fail_trimming_tsv = channel.empty()
    def ch_strand_check_tsv = channel.empty()
    def ch_fastq_meta = channel.empty()
    def ch_rmats_read_outcomes = channel.empty()
    def ch_rmats_summary = channel.empty()
    def ch_splicing_results = channel.empty()
    def ch_psi_pca_input = channel.empty()

    // Each input the samplesheet gives a sample, for the steps that read it
    ch_input_fastq = ch_samplesheet
        .filter { _meta, fastqs, _genome_bam, _transcriptome_bam, _salmon_results -> fastqs }
        .map { meta, fastqs, _genome_bam, _transcriptome_bam, _salmon_results -> [ meta, fastqs ] }
    ch_input_genome_bam = ch_samplesheet
        .filter { _meta, _fastqs, genome_bam, _transcriptome_bam, _salmon_results -> genome_bam }
        .map { meta, _fastqs, genome_bam, _transcriptome_bam, _salmon_results -> [ meta, genome_bam ] }
    ch_input_transcriptome_bam = ch_samplesheet
        .filter { _meta, _fastqs, _genome_bam, transcriptome_bam, _salmon_results -> transcriptome_bam }
        .map { meta, _fastqs, _genome_bam, transcriptome_bam, _salmon_results -> [ meta, transcriptome_bam ] }
    ch_input_salmon_results = ch_samplesheet
        .filter { _meta, _fastqs, _genome_bam, _transcriptome_bam, salmon_results -> salmon_results }
        .map { meta, _fastqs, _genome_bam, _transcriptome_bam, salmon_results -> [ meta, salmon_results ] }

    // PIPELINE_INITIALISATION has already collected every run of a sample under its sample
    // id, so all that is left to decide here is whether a sample has more than one run and
    // therefore needs its fastq files concatenated first
    ch_input_fastq
        .branch { meta, fastq ->
            def runs = meta.single_end ? fastq.size() : fastq.size().intdiv(2)
            single: runs == 1
            return [meta, fastq]
            multiple: runs > 1
            return [meta, fastq]
        }
        .set { ch_fastq }

    //
    // Sample id and condition, in samplesheet order, from the channel
    // PIPELINE_INITIALISATION emits. rMATS needs these as values rather than as a sheet
    // to read, and taking them from here is what keeps it from parsing --input again.
    //
    ch_samples = ch_samplesheet.map { row -> [ row[0].id, row[0].condition ] }

    // Sample id to its design row, for the methods that need the values
    ch_design_rows = ch_design.map { design -> design.splitCsv(header: true, quote: '"').collectEntries { row -> [row.sample, row] } }

    ch_samplesheet_tuple = ch_samplesheet_file.map { samplesheet -> [ [ id: 'samplesheet' ], samplesheet ] }

    // rMATS takes the read type and the library type from the first sample of a
    // contrast, so every sample has to agree on both. The library type of an 'auto'
    // sample is only known once it has been inferred, so it is checked again on the
    // genome BAM files further down
    if (params.rmats && input_routes.genome) {
        rmatsReadError(ch_samplesheet)
        rmatsStrandednessError(ch_samplesheet.filter { row -> row[0].strandedness != 'auto' })
    }

    // ASpli counts every sample with one library type, so the read type is checked
    // before the samples are aligned
    if (params.aspli && input_routes.genome) {
        aspliReadError(ch_samplesheet)
    }

    //
    // MODULE: Transcript table of the GTF
    //
    // One gffread table with the gene ID, name and biotype of each transcript, which
    // the annotation tables read
    GFFREAD_TX2GENE(ch_gtf.map { gtf -> [[id: gtf.baseName], gtf] }, [])

    //
    // MODULE: Gene and transcript annotation tables of the GTF
    //
    // Made for every run, as a reference of the gene names, and used to write copies of
    // the results tables with the gene name next to each gene ID
    GENEANNOTATION_TABLES(GFFREAD_TX2GENE.out.tsv)
    ch_gene_annotation = GENEANNOTATION_TABLES.out.gene.first()

    //
    // MODULE: Concatenate FastQ technical replicates if required
    //
    if (input_routes.fastq) {
        CAT_FASTQ(ch_fastq.multiple)
        CAT_FASTQ.out.reads.mix(ch_fastq.single).set { ch_cat_fastq }
        ch_fastq_meta = ch_cat_fastq.map { meta, _reads -> meta }

        //
        // SUBWORKFLOW: Read QC and trim adapters with TrimGalore!
        //
        FASTQ_FASTQC_UMITOOLS_TRIMGALORE(
            ch_cat_fastq,
            params.skip_fastqc,
            false,
            true,
            params.skip_trimming,
            0,
            0,
        )
        ch_trim_read_count = FASTQ_FASTQC_UMITOOLS_TRIMGALORE.out.trim_read_count

        //
        // SUBWORKFLOW: Infer the strandedness of the samples set to 'auto' with Salmon
        //
        // The Salmon index of `PREPARE_GENOME` is used where there is one, which is when
        // the salmon pseudo aligner is run or an index is given alongside `star_salmon`
        INFER_STRANDEDNESS(
            FASTQ_FASTQC_UMITOOLS_TRIMGALORE.out.reads,
            ch_fasta,
            ch_transcript_fasta,
            ch_gtf,
            ch_salmon_index,
            !(input_routes.pseudo_salmon || (params.salmon_index && input_routes.star_salmon)),
            params.stranded_threshold,
            params.unstranded_threshold,
        )
        ch_trim_reads = INFER_STRANDEDNESS.out.reads

        // Parse custom evaluation warnings if reading maps fall below specific metric criteria
        ch_trim_read_count
            .map { meta, num_reads ->
                pass_trimmed_reads[meta.id] = true
                if (num_reads <= params.min_trimmed_reads.toFloat()) {
                    pass_trimmed_reads[meta.id] = false
                    return ["${meta.id}\t${num_reads}"]
                }
            }
            .collect()
            .map { tsv_data ->
                def header = ["Sample", "Reads after trimming"]
                multiqcTsvFromList(tsv_data, header)
            }
            .set { ch_fail_trimming_multiqc }
    }

    //
    // MODULE: BED12 annotation for RSeQC, made for the strand check and the junction
    // saturation of the genome BAM files, or for a genome BAM samplesheet with an 'auto' sample
    //
    def strand_check_genome_bam = params.strand_check && input_routes.genome
    def rseqc_genome_bam = strand_check_genome_bam || (!params.skip_junction_saturation && input_routes.genome)
    if (rseqc_genome_bam || input_routes.input_types.genome_bam) {
        ch_gtf_for_bed = rseqc_genome_bam
            ? ch_gtf
            : ch_gtf
                .combine(ch_input_genome_bam.filter { meta, _bam -> meta.strandedness == 'auto' })
                .map { items -> items.first() }
                .first()
        GFFREAD_GTF2BED(ch_gtf_for_bed.map { gtf -> [[id: gtf.baseName], gtf] }, [])
        ch_gene_bed = GFFREAD_GTF2BED.out.bed.map { _meta, bed -> bed }
    }

    //
    // SUBWORKFLOW: Genome BAM files from the samplesheet, checked against the genome and sorted
    //
    if (input_routes.input_types.genome_bam) {
        SAMTOOLS_SPLITHEADER_GENOME(ch_input_genome_bam)
        ch_checked_genome_bam = SAMTOOLS_SPLITHEADER_GENOME.out.sequences
            .combine(ch_fai.map { _meta, fai -> fai })
            .map { meta, sequences, fai ->
                checkBamReferenceSequences(meta, sequences, fai, 'the genome FASTA')
                return meta.id
            }
            .join(ch_input_genome_bam.map { meta, bam -> [ meta.id, meta, bam ] })
            .map { _id, meta, bam -> [ meta, bam ] }
        BAM_SORT_STATS_SAMTOOLS(ch_checked_genome_bam, ch_fasta.map { fasta -> [[:], fasta, []] })

        //
        // SUBWORKFLOW: Infer the strandedness of the samples set to 'auto' with RSeQC
        //
        INFER_STRANDEDNESS_BAM(
            BAM_SORT_STATS_SAMTOOLS.out.bam.join(BAM_SORT_STATS_SAMTOOLS.out.index),
            ch_gene_bed,
            params.stranded_threshold,
            params.unstranded_threshold,
        )
        ch_genome_bam = INFER_STRANDEDNESS_BAM.out.bam_bai.map { meta, bam, _bai -> [meta, bam] }
        ch_genome_bam_index = INFER_STRANDEDNESS_BAM.out.bam_bai.map { meta, _bam, bai -> [meta, bai] }
        ch_rseqc_txt = INFER_STRANDEDNESS_BAM.out.txt
        ch_samtools_stats = BAM_SORT_STATS_SAMTOOLS.out.stats
        ch_samtools_flagstat = BAM_SORT_STATS_SAMTOOLS.out.flagstat
        ch_samtools_idxstats = BAM_SORT_STATS_SAMTOOLS.out.idxstats
    }

    //
    // SUBWORKFLOW: Align the reads of samples with no genome BAM file with STAR
    //
    if (input_routes.star) {
        FASTQ_ALIGN_STAR(
            ch_trim_reads,
            ch_star_index.map { index -> [[:], index] },
            ch_gtf.map { gtf -> [[:], gtf] },
            params.star_ignore_sjdbgtf,
            ch_fasta.map { fasta -> [[:], fasta, []] },
            [[:], [], []],
        )
        ch_genome_bam = FASTQ_ALIGN_STAR.out.bam           // [meta, bam]
        ch_genome_bam_index = FASTQ_ALIGN_STAR.out.index
        // Salmon's alignment mode reads the transcriptome BAM as STAR wrote it, not coordinate sorted
        ch_transcriptome_bam_for_salmon = FASTQ_ALIGN_STAR.out.orig_bam_transcript
        ch_samtools_stats = FASTQ_ALIGN_STAR.out.stats
        ch_samtools_flagstat = FASTQ_ALIGN_STAR.out.flagstat
        ch_samtools_idxstats = FASTQ_ALIGN_STAR.out.idxstats
        ch_star_multiqc = FASTQ_ALIGN_STAR.out.log_final
        ch_splicing_results = ch_splicing_results.mix(splicingResults(FASTQ_ALIGN_STAR.out.log_final, 'star_log'))
    }

    //
    // SUBWORKFLOW: Transcriptome BAM files from the samplesheet, checked against the
    // transcript FASTA they must have been aligned to. They are quantified as they are, and
    // only sorted for their alignment statistics when there are no genome BAM files to
    // report those
    //
    if (input_routes.input_types.transcriptome_bam) {
        SAMTOOLS_SPLITHEADER_TRANSCRIPTOME(ch_input_transcriptome_bam)
        ch_transcriptome_bam_for_salmon = SAMTOOLS_SPLITHEADER_TRANSCRIPTOME.out.sequences
            .combine(ch_transcript_fai.map { _meta, fai -> fai })
            .map { meta, sequences, fai ->
                checkBamReferenceSequences(meta, sequences, fai, 'the transcript FASTA')
                return meta.id
            }
            .join(ch_input_transcriptome_bam.map { meta, bam -> [ meta.id, meta, bam ] })
            .map { _id, meta, bam -> [ meta, bam ] }

        if (!input_routes.genome) {
            BAM_SORT_STATS_SAMTOOLS_TRANSCRIPTOME(ch_transcriptome_bam_for_salmon, ch_transcript_fasta.map { fasta -> [[:], fasta, []] })
            ch_samtools_stats = BAM_SORT_STATS_SAMTOOLS_TRANSCRIPTOME.out.stats
            ch_samtools_flagstat = BAM_SORT_STATS_SAMTOOLS_TRANSCRIPTOME.out.flagstat
            ch_samtools_idxstats = BAM_SORT_STATS_SAMTOOLS_TRANSCRIPTOME.out.idxstats
        }
    }

    // ====================================================================
    // EXON SPLICING ENGINES
    // ====================================================================


    if (input_routes.genome) {
        //
        // MODULE: Splice junctions RSeQC finds in growing subsets of the reads of each genome BAM
        //
        if (!params.skip_junction_saturation) {
            RSEQC_JUNCTIONSATURATION(
                ch_genome_bam.join(ch_genome_bam_index),
                ch_gene_bed,
            )
            ch_junction_saturation = RSEQC_JUNCTIONSATURATION.out.rscript
        }

        //
        // MODULE: Check the strandedness used against the one RSeQC infers from the genome BAM
        //
        // A sample passes when RSeQC agrees with the strandedness it was analysed with, given
        // in the samplesheet or inferred with Salmon for an 'auto' sample. Unlike nf-core/rnaseq,
        // an 'auto' sample Salmon could not call is compared as the 'unstranded' it was analysed
        // as. A genome BAM sample inferred with RSeQC already has its report, so RSeQC is not
        // run again
        if (params.strand_check) {
            RSEQC_INFEREXPERIMENT(
                ch_genome_bam.join(ch_genome_bam_index).filter { meta, _bam, _bai -> !meta.rseqc_strand_analysis },
                ch_gene_bed,
            )
            ch_rseqc_txt = ch_rseqc_txt.mix(RSEQC_INFEREXPERIMENT.out.txt)

            ch_strand_check_multiqc = ch_rseqc_txt
                .map { meta, strand_log ->
                    def rseqc_inferred_strand = getInferexperimentStrandedness(strand_log, params.stranded_threshold, params.unstranded_threshold)
                    def rseqc_strandedness = rseqc_inferred_strand.inferred_strandedness

                    def status = 'fail'
                    def multiqc_lines = []
                    if (meta.salmon_strand_analysis) {
                        // Compared with the strandedness the sample was analysed with, which is
                        // 'unstranded' where Salmon could not call it, so it is never undetermined
                        if (meta.strandedness == rseqc_strandedness) {
                            status = 'pass'
                        }
                        // MultiQC merges rows with the same sample name, and trims the
                        // trailing space nf-core/rnaseq adds, so the Salmon row is labelled
                        multiqc_lines = [
                            "${meta.id} (Salmon)\tSalmon\t${status}\tauto\t${meta.salmon_strand_analysis.values().join('\t')}",
                            "${meta.id}\tRSeQC\t${status}\tauto\t${rseqc_inferred_strand.values().join('\t')}"
                        ]
                    }
                    else if (meta.rseqc_strand_analysis) {
                        // The strandedness was called from this same report, so there is
                        // nothing to compare it with, only whether it could be called at all
                        if (rseqc_strandedness != 'undetermined') {
                            status = 'pass'
                        }
                        multiqc_lines = [ "${meta.id}\tRSeQC\t${status}\tauto\t${rseqc_inferred_strand.values().join('\t')}" ]
                    }
                    else {
                        if (meta.strandedness == rseqc_strandedness) {
                            status = 'pass'
                        }
                        multiqc_lines = [ "${meta.id}\tRSeQC\t${status}\t${meta.strandedness}\t${rseqc_inferred_strand.values().join('\t')}" ]
                    }
                    if (status == 'fail' && !meta.rseqc_strand_analysis) {
                        log.warn("Strandedness check failed for sample '${meta.id}': it was analysed as '${meta.strandedness}', but RSeQC infers '${rseqc_strandedness}' from the genome BAM.")
                    }
                    return multiqc_lines
                }
                .flatten()
                .collect()
                .map { tsv_data ->
                    def header = [
                        "Sample",
                        "Strand inference method",
                        "Status",
                        "Provided strandedness",
                        "Inferred strandedness",
                        "Sense (%)",
                        "Antisense (%)",
                        "Unstranded (%)"
                    ]
                    multiqcTsvFromList(tsv_data, header)
                }
        }

        if (params.dexseq_exon) {
            DEXSEQ_DEU(
                ch_gtf,
                ch_genome_bam,
                ch_dexseq_gff,
                params.gff_dexseq as boolean,
                ch_design,
                ch_contrastsheet,
                ch_gene_annotation,
            )
            ch_splicing_results = ch_splicing_results
                .mix(splicingResults(DEXSEQ_DEU.out.counts, 'dexseq_counts'))
                .mix(splicingResults(DEXSEQ_DEU.out.dexseq_exon_results_tsv, 'dexseq_deu_bins'))
                .mix(splicingResults(DEXSEQ_DEU.out.dexseq_gene_results_tsv, 'dexseq_deu_genes'))
        }

        if (params.edger_exon) {
            EDGER_DEU(
                ch_gtf,
                ch_genome_bam,
                ch_contrastsheet,
                ch_design,
                ch_gene_annotation,
            )
            ch_splicing_results = ch_splicing_results
                .mix(splicingResults(EDGER_DEU.out.results, 'edger_exons'))
                .mix(splicingResults(EDGER_DEU.out.simes, 'edger_genes'))
        }

        if (params.rmats) {
            rmatsStrandednessError(ch_genome_bam)

            def ch_rmats_read_len = params.rmats_read_len
                ? channel.value(params.rmats_read_len)
                : ch_samtools_stats
                    .toList()
                    .map { samples_stats ->
                        def read_lengths = getSamtoolsStatsMedianReadLength(samples_stats)
                        if (read_lengths.median != null) {
                            log.info("rMATS read length: ${read_lengths.median}, the median read length of the genome BAM files")
                            return read_lengths.median
                        }
                        error("Cannot infer the rMATS read length: the genome BAM files of ${read_lengths.samples_without_reads.join(', ')} have no reads. Set it with --rmats_read_len.")
                    }

            // rMATS pairs treatment and control samples by their position within a
            // condition, so the samplesheet order of `ch_samples` is what it works from
            RMATS(
                ch_samples,
                ch_contrastsheet,
                ch_design_rows,
                ch_genome_bam,
                ch_gtf.map { gtf -> [[:], gtf] },
                ch_rmats_read_len,
                params.rmats_paired_stats,
            )
            ch_rmats_read_outcomes = RMATS.out.read_outcomes
            ch_rmats_summary = RMATS.out.summary
            ch_splicing_results = ch_splicing_results
                .mix(splicingResults(RMATS.out.summary, 'rmats_summary'))
                .mix(splicingResults(RMATS.out.mats.transpose().filter { _meta, txt -> txt.name.endsWith('.MATS.JC.txt') }, 'rmats_jc'))
        }

        if (params.sashimi_plot == true) {
            VISUALISE_MISO(
                ch_gtf,
                ch_genome_bam,
                ch_genome_bam_index,
                params.fig_width,
                params.fig_height,
                params.miso_genes,
                params.miso_genes_file ?: false,
            )
        }

        if (params.leafcutter == true) {
            // The genome and the annotation are what give a strand to the junctions of an
            // unstranded sample, see the subworkflow
            LEAFCUTTER(
                ch_genome_bam,
                ch_genome_bam_index,
                ch_fasta.combine(ch_fai).map { fasta, _meta, fai -> [[id: fasta.baseName], fasta, fai] }.first(),
                ch_gtf.map { gtf -> [[id: gtf.baseName], gtf] }.first(),
                ch_contrastsheet,
                ch_design_rows,
                Math.max(params.leafcutter_ds_min_samples_per_intron, params.leafcutter_ds_min_samples_per_group),
            )
            ch_leafcutter_strand_summary = LEAFCUTTER.out.strand_summary
            ch_splicing_results = ch_splicing_results
                .mix(splicingResults(LEAFCUTTER.out.numers, 'leafcutter_numers'))
                .mix(splicingResults(LEAFCUTTER.out.cluster_significance, 'leafcutter_ds'))
        }

        if (params.aspli) {
            ASPLI(
                ch_genome_bam,
                ch_genome_bam_index,
                ch_gtf.map { gtf -> [[id: gtf.baseName], gtf] }.first(),
                ch_contrastsheet,
                params.aspli_read_len ?: 0,
                ch_gene_annotation,
                params.aspli_bin_fdr,
            )
            ch_splicing_results = ch_splicing_results
                .mix(splicingResults(ASPLI.out.gb_du.transpose().filter { _meta, tsv -> tsv.name.endsWith('.bins_du.tsv') }, 'aspli_bins'))
                .mix(splicingResults(ASPLI.out.j_du.transpose().filter { _meta, tsv -> tsv.name.endsWith('.locale_clusters.tsv') }, 'aspli_clusters'))
        }
    }

    // ====================================================================
    // TRANSCRIPT ALIGNMENT & QUANTIFICATION ENGINES (SALMON)
    // ====================================================================

    if (input_routes.star_salmon) {
        // Salmon detects the library type of an 'auto' transcriptome BAM itself, with
        // --libType A, unless --salmon_quant_libtype sets one for every sample. Reads given
        // as FASTQ have had theirs inferred already, so they are never 'auto' here
        ch_transcriptome_bam_for_salmon
            .branch { meta, bam ->
                auto_strand: meta.strandedness == 'auto' && !params.salmon_quant_libtype
                return [meta, bam]
                known_strand: true
                return [meta, bam]
            }
            .set { ch_salmon_bam }

        SALMON_QUANT_STAR(
            ch_salmon_bam.known_strand,
            [],
            ch_gtf,
            ch_transcript_fasta,
            true,
            params.salmon_quant_libtype ?: '',
        )

        SALMON_QUANT_STAR_AUTO(
            ch_salmon_bam.auto_strand,
            [],
            ch_gtf,
            ch_transcript_fasta,
            true,
            'A',
        )

        // Salmon writes no library format counts in alignment mode, so the meta map takes the
        // strandedness of the library type Salmon detected and quantified the sample with
        SALMON_QUANT_STAR_AUTO.out.results
            .join(SALMON_QUANT_STAR_AUTO.out.json_info)
            .map { meta, results, json ->
                def salmon_library_type = getSalmonLibraryTypeStrandedness(json)
                def strandedness = salmon_library_type.inferred_strandedness
                if (strandedness == 'undetermined') {
                    log.warn("Strandedness of sample '${meta.id}' could not be read from the library type Salmon detected, '${salmon_library_type.library_type}', so it is reported as 'unstranded'. Set it in the samplesheet if that is wrong.")
                    strandedness = 'unstranded'
                }
                return [meta + [strandedness: strandedness, salmon_library_type: salmon_library_type.library_type], results]
            }
            .mix(SALMON_QUANT_STAR.out.results)
            .set { ch_salmon_results }

        QUANT_TXIMPORT_STAR_SALMON(
            ch_samplesheet_tuple,
            ch_salmon_results,
            ch_gtf,
            params.gtf_group_features,
            params.gtf_extra_attributes,
            'salmon',
            false,
        )
        if (params.suppa && !params.suppa_tpm) {
            SUPPATPM_STAR_SALMON(QUANT_TXIMPORT_STAR_SALMON.out.tpm_transcript.map { _meta, tpm -> [[id: 'suppa_tpm'], tpm] })
        }

        if (params.dexseq_dtu) {
            DRIMSEQ_DEXSEQ_DTU_STAR_SALMON(
                QUANT_TXIMPORT_STAR_SALMON.out.merged_transcript_rds.map { _meta, rds -> rds },
                QUANT_TXIMPORT_STAR_SALMON.out.tx2gene.map { _meta, tx2gene -> tx2gene },
                ch_design,
                ch_contrastsheet,
                ch_gene_annotation,
                params.stager_alpha,
            )
            ch_splicing_results = ch_splicing_results
                .mix(splicingResults(DRIMSEQ_DEXSEQ_DTU_STAR_SALMON.out.dexseq_exon_results_tsv, 'dexseq_dtu_transcripts', 'STAR'))
                .mix(splicingResults(DRIMSEQ_DEXSEQ_DTU_STAR_SALMON.out.dexseq_gene_results_tsv, 'dexseq_dtu_genes', 'STAR'))
                .mix(splicingResults(DRIMSEQ_DEXSEQ_DTU_STAR_SALMON.out.stager_padj_tsv, 'stager', 'STAR'))
        }

        if (params.suppa) {
            ch_suppa_tpm = params.suppa_tpm ? ch_suppa_tpm : SUPPATPM_STAR_SALMON.out.tpm.map { _meta, tpm -> tpm }
            SUPPA_STAR_SALMON(
                ch_gtf.map { gtf -> [[ id: gtf.baseName ], gtf] },
                ch_suppa_tpm.map { tpm_psi -> [[ id: tpm_psi.baseName ], tpm_psi] },
                ch_samples,
                ch_contrastsheet,
                params.suppa_per_local_event,
                params.generateevents_boundary,
                params.generateevents_threshold,
                params.generateevents_exon_length,
                params.generateevents_event_type,
                params.generateevents_pool_genes,
                params.psiperevent_total_filter,
                params.diffsplice_local_event,
                params.diffsplice_isoform,
                params.diffsplice_method,
                params.diffsplice_area,
                params.diffsplice_lower_bound,
                params.diffsplice_alpha,
                params.diffsplice_tpm_threshold,
                params.diffsplice_nan_threshold,
                params.diffsplice_gene_correction,
                params.diffsplice_paired,
                params.diffsplice_median,
                params.clusterevents_local_event,
                params.clusterevents_isoform,
                params.clusterevents_dpsithreshold,
                params.clusterevents_eps,
                params.clusterevents_metric,
                params.clusterevents_min_pts,
                params.clusterevents_method,
                params.clusterevents_sigthreshold ?: false,
                params.clusterevents_separation ?: false,
                params.suppa_per_isoform,
                ch_gene_annotation,
            )
            ch_splicing_results = ch_splicing_results
                .mix(splicingResults(SUPPA_STAR_SALMON.out.suppa_local_psi, 'suppa_psi', 'STAR'))
                .mix(suppaContrastResults(SUPPA_STAR_SALMON.out.dpsi_local, ch_contrastsheet, 'suppa_events', 'STAR'))
                .mix(suppaContrastResults(SUPPA_STAR_SALMON.out.dpsi_isoform, ch_contrastsheet, 'suppa_isoforms', 'STAR'))
            ch_psi_pca_input = ch_psi_pca_input.mix(
                SUPPA_STAR_SALMON.out.suppa_local_psi.map { _meta, psi -> psi }
                    .combine(ch_suppa_tpm)
                    .combine(SUPPA_STAR_SALMON.out.ioe_events.map { _meta, ioe -> ioe })
                    .map { psi, tpm, ioe -> [[id: 'star_salmon', route: 'STAR'], psi, tpm, ioe] }
            )
        }
    }

    if (input_routes.pseudo_salmon) {
        SALMON_QUANT_SALMON(
            ch_trim_reads,
            ch_salmon_index,
            ch_gtf,
            [],
            false,
            params.salmon_quant_libtype ?: '',
        )
        ch_salmon_results = SALMON_QUANT_SALMON.out.results
    }
    else if (input_routes.salmon_results) {
        // Every step that reads the Salmon results needs the extracted directories
        ch_salmon_results = UNTAR_SALMON_RESULTS(ch_input_salmon_results).untar
    }

    if (input_routes.pseudo_salmon || input_routes.salmon_results) {
        QUANT_TXIMPORT_SALMON(
            ch_samplesheet_tuple,
            ch_salmon_results,
            ch_gtf,
            params.gtf_group_features,
            params.gtf_extra_attributes,
            'salmon',
            false,
        )
        if (params.suppa && !params.suppa_tpm) {
            SUPPATPM_SALMON(QUANT_TXIMPORT_SALMON.out.tpm_transcript.map { _meta, tpm -> [[id: 'suppa_tpm'], tpm] })
        }

        if (params.dexseq_dtu) {
            DRIMSEQ_DEXSEQ_DTU_SALMON(
                QUANT_TXIMPORT_SALMON.out.merged_transcript_rds.map { _meta, rds -> rds },
                QUANT_TXIMPORT_SALMON.out.tx2gene.map { _meta, tx2gene -> tx2gene },
                ch_design,
                ch_contrastsheet,
                ch_gene_annotation,
                params.stager_alpha,
            )
            ch_splicing_results = ch_splicing_results
                .mix(splicingResults(DRIMSEQ_DEXSEQ_DTU_SALMON.out.dexseq_exon_results_tsv, 'dexseq_dtu_transcripts', 'Salmon'))
                .mix(splicingResults(DRIMSEQ_DEXSEQ_DTU_SALMON.out.dexseq_gene_results_tsv, 'dexseq_dtu_genes', 'Salmon'))
                .mix(splicingResults(DRIMSEQ_DEXSEQ_DTU_SALMON.out.stager_padj_tsv, 'stager', 'Salmon'))
        }

        if (params.suppa) {
            ch_suppa_tpm = params.suppa_tpm ? ch_suppa_tpm : SUPPATPM_SALMON.out.tpm.map { _meta, tpm -> tpm }
            SUPPA_SALMON(
                ch_gtf.map { gtf -> [ [ id: gtf.baseName ] , gtf] },
                ch_suppa_tpm.map { tpm_psi -> [ [ id: tpm_psi.baseName ] , tpm_psi] },
                ch_samples,
                ch_contrastsheet,
                params.suppa_per_local_event,
                params.generateevents_boundary,
                params.generateevents_threshold,
                params.generateevents_exon_length,
                params.generateevents_event_type,
                params.generateevents_pool_genes,
                params.psiperevent_total_filter,
                params.diffsplice_local_event,
                params.diffsplice_isoform,
                params.diffsplice_method,
                params.diffsplice_area,
                params.diffsplice_lower_bound,
                params.diffsplice_alpha,
                params.diffsplice_tpm_threshold,
                params.diffsplice_nan_threshold,
                params.diffsplice_gene_correction,
                params.diffsplice_paired,
                params.diffsplice_median,
                params.clusterevents_local_event,
                params.clusterevents_isoform,
                params.clusterevents_dpsithreshold,
                params.clusterevents_eps,
                params.clusterevents_metric,
                params.clusterevents_min_pts,
                params.clusterevents_method,
                params.clusterevents_sigthreshold ?: false,
                params.clusterevents_separation ?: false,
                params.suppa_per_isoform,
                ch_gene_annotation,
            )
            ch_splicing_results = ch_splicing_results
                .mix(splicingResults(SUPPA_SALMON.out.suppa_local_psi, 'suppa_psi', 'Salmon'))
                .mix(suppaContrastResults(SUPPA_SALMON.out.dpsi_local, ch_contrastsheet, 'suppa_events', 'Salmon'))
                .mix(suppaContrastResults(SUPPA_SALMON.out.dpsi_isoform, ch_contrastsheet, 'suppa_isoforms', 'Salmon'))
            ch_psi_pca_input = ch_psi_pca_input.mix(
                SUPPA_SALMON.out.suppa_local_psi.map { _meta, psi -> psi }
                    .combine(ch_suppa_tpm)
                    .combine(SUPPA_SALMON.out.ioe_events.map { _meta, ioe -> ioe })
                    .map { psi, tpm, ioe -> [[id: 'salmon', route: 'Salmon'], psi, tpm, ioe] }
            )
        }
    }

    // With both Salmon routes, the pseudo-aligned results replace the STAR ones above, so
    // IsoformSwitchAnalyzeR reads those
    if (params.isoformswitchanalyzer && (input_routes.star_salmon || input_routes.pseudo_salmon || input_routes.salmon_results)) {
        // The Salmon directories of all the samples, sorted so that the task hash does not
        // depend on the order the quantifications finished in. The module picks the samples
        // of each contrast
        ch_isa_salmon = ch_salmon_results
            .toSortedList { a, b -> a[0].id <=> b[0].id }
            .map { results -> results.collect { _meta, dir -> dir } }

        ISOFORMSWITCHANALYZER(
            ch_contrastsheet.map { row ->
                [row.blocking ? [id: row.contrast, blocking: row.blocking] : [id: row.contrast], row.control, row.treatment]
            },
            ch_design,
            ch_isa_salmon,
            ch_gtf,
            ch_transcript_fasta,
            params.isoformswitchanalyzer_alpha,
            params.isoformswitchanalyzer_dIF,
        )
        // The Salmon results of the Salmon route replace those of the STAR route when both run
        def isa_route = input_routes.pseudo_salmon || input_routes.salmon_results ? 'Salmon' : 'STAR'
        ch_splicing_results = ch_splicing_results
            .mix(ISOFORMSWITCHANALYZER.out.isoformswitchanalyzer_isoformFeatures.map { meta, csv -> [[kind: 'isa_features', route: isa_route, id: meta.id], csv] })
    }

    //
    // MODULE: PCA of the SUPPA2 event PSI of each route, which the MultiQC report plots
    //
    if (!params.skip_psi_pca) {
        SUPPA2QC(ch_psi_pca_input)
        ch_splicing_results = ch_splicing_results
            .mix(SUPPA2QC.out.pca.map { meta, tsv -> [[kind: 'psi_pca', route: meta.route, id: ''], tsv] })
            .mix(SUPPA2QC.out.variance.map { meta, tsv -> [[kind: 'psi_pca_variance', route: meta.route, id: ''], tsv] })
            .mix(SUPPA2QC.out.loadings.map { meta, tsv -> [[kind: 'psi_pca_loadings', route: meta.route, id: ''], tsv] })
    }

    // The sheets give the conditions and blocking of each contrast for the design check, and
    // the gene annotation maps the gene names some tools report to gene IDs
    ch_splicing_results = ch_splicing_results
        .mix(ch_contrastsheet_file.map { csv -> [[kind: 'contrasts', route: '', id: ''], csv] })
        .mix(
            ch_samples
                .map { id, condition -> "${id},${condition}" }
                .collectFile(name: 'sample_conditions.csv', seed: 'sample,condition\n', newLine: true, sort: true)
                .map { csv -> [[kind: 'samplesheet', route: '', id: ''], csv] }
        )
        .mix(splicingResults(ch_gene_annotation, 'gene_annotation'))

    //
    // Module: Generate stranded coverage bigWig files for visualisation in genome browsers
    //
    if (input_routes.genome && !params.skip_bigwig) {

        BEDTOOLS_GENOMECOV_FORWARD(
            ch_genome_bam.map { meta, bam -> [ meta, bam, 0 ]},
            ch_chrom_sizes.map { _meta, sizes -> sizes }, 'bedGraph', true)
        BEDTOOLS_GENOMECOV_REVERSE(ch_genome_bam.map { meta, bam -> [ meta, bam, 0]}, ch_chrom_sizes.map { _meta, sizes -> sizes }, 'bedGraph', true)

        BEDGRAPH_TO_BIGWIG_FORWARD(BEDTOOLS_GENOMECOV_FORWARD.out.genomecov, ch_chrom_sizes.map { _meta, sizes -> sizes })
        BEDGRAPH_TO_BIGWIG_REVERSE(BEDTOOLS_GENOMECOV_REVERSE.out.genomecov, ch_chrom_sizes.map { _meta, sizes -> sizes })
    }

    // ====================================================================
    // REPORTING LAYER & VERSION COLLATOR SYNC
    // ====================================================================

    def ch_collated_versions = channel.topic('versions')
        // Read via Nextflow's Path API so remote work directories remain supported.
        .map { entry -> entry instanceof Path ? entry.text : entry }
        .toList()
        .map { versions -> collectVersions(versions, workflow.nextflow.version) }
        .collectFile(
            storeDir: "${outdir}/pipeline_info",
            name: 'nf_core_'  +  'rnasplice_software_'  + 'mqc_'  + 'versions.yml',
            sort: true,
            newLine: true
        )

    if (input_routes.fastq) {
        ch_multiqc_files = ch_multiqc_files
            .mix(FASTQ_FASTQC_UMITOOLS_TRIMGALORE.out.fastqc_zip)
            .mix(FASTQ_FASTQC_UMITOOLS_TRIMGALORE.out.trim_zip)
            .mix(FASTQ_FASTQC_UMITOOLS_TRIMGALORE.out.trim_log)
            .mix(FASTQ_FASTQC_UMITOOLS_TRIMGALORE.out.trim_json)
        ch_fail_trimming_tsv = ch_fail_trimming_multiqc
    }

    if (input_routes.pseudo_salmon) {
        ch_multiqc_files = ch_multiqc_files.mix(ch_salmon_results)
    }

    if (input_routes.star) {
        ch_multiqc_files = ch_multiqc_files.mix(ch_star_multiqc)
    }

    if (input_routes.genome || input_routes.input_types.transcriptome_bam) {
        ch_multiqc_files = ch_multiqc_files
            .mix(ch_samtools_stats)
            .mix(ch_samtools_flagstat)
            .mix(ch_samtools_idxstats)
            .mix(ch_rseqc_txt)
            .mix(ch_junction_saturation)

        if (params.edger_exon && input_routes.genome) {
            ch_multiqc_files = ch_multiqc_files.mix(EDGER_DEU.out.featureCounts_summary)
        }

        if (strand_check_genome_bam) {
            ch_strand_check_tsv = ch_strand_check_multiqc
        }
    }

    MULTIQC_RNASPLICE(
        ch_multiqc_files,
        ch_fail_trimming_tsv,
        ch_strand_check_tsv,
        ch_fastq_meta,
        ch_leafcutter_strand_summary,
        ch_rmats_read_outcomes,
        ch_rmats_summary,
        ch_splicing_results,
        ch_collated_versions,
        multiqc_config,
        multiqc_logo,
        multiqc_methods_description,
    )

    emit:
    multiqc_report = MULTIQC_RNASPLICE.out.report // channel: /path/to/multiqc_report.html
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// Label the result tables of a splicing analysis for CUSTOM_SPLICINGSUMMARY, by their
// meta.id, which is the sample or the contrast
//
def splicingResults(ch_results, kind, route = '') {
    return ch_results.map { meta, result -> [[kind: kind, route: route, id: meta.id], result] }
}

//
// SUPPA2 names its contrasts after their conditions, so the contrastsheet gives their names.
// SUPPA2 ignores blocking, so contrasts with the same conditions share their results
//
def suppaContrastResults(ch_dpsi, ch_contrastsheet, kind, route) {
    return ch_dpsi
        .map { meta, dpsi -> [meta.treatment, meta.control, dpsi] }
        .combine(ch_contrastsheet.map { row -> [row.treatment, row.control, row.contrast] }, by: [0, 1])
        .map { _treatment, _control, dpsi, contrast -> [[kind: kind, route: route, id: contrast], dpsi] }
}
