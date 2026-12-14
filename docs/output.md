# nf-core/rnasplice: Output

## Introduction

This document describes the output produced by the pipeline. Most of the plots are taken from the MultiQC report generated from the [full-sized test dataset](https://github.com/nf-core/test-datasets/tree/rnasplice#full-test-dataset-origin) for the pipeline using a command similar to the one below:

```bash
nextflow run nf-core/rnasplice -profile test_full,<docker/singularity/institute>
```

The directories listed below will be created in the results directory after the pipeline has finished. All paths are relative to the top-level results directory.

## Pipeline overview

The pipeline is built using [Nextflow](https://www.nextflow.io/) and processes data using the following steps:

- Preprocessing
  - [cat](#cat) - Merge re-sequenced FastQ files.
  - [FastQC](#fastqc) - Raw read QC.
  - [TrimGalore](#trimgalore) - Adapter and quality trimming
- Alignment and quantification.
  - [STAR and Salmon](#star-and-salmon) - Fast spliced aware genome alignment and transcriptome quantification.
  - [STAR and featureCounts](#star-and-featurecounts) - Memory efficient quantification.
  - [STAR and DEXSeq Count](#star-and-dexseq-count) - Alignment and quantification of expression levels
- Alignment post-processing.
  - [SAMtools](#samtools) - Sort and index alignments
- Other steps.
  - [BEDTools and bedGraphToBigWig](#bedtools-and-bedgraphtobigwig) - Create bigWig coverage files
- Quality control.
  - [RSeQC](#rseqc) - Strandedness check and junction saturation of the genome alignments
  - [MultiQC](#multiqc) - Aggregate report describing results and QC from the whole pipeline
- Pseudo-alignment and quantification.
  - [Salmon](#salmon) - Wicked fast gene and isoform quantification relative to the transcriptome
- [Leafcutter](#leafcutter) - Quantification of splicing with Leafcutter.
- Differential Exon Usage (DEU).
  - [DEXSeq](#dexseq) - For differential exon usage analysis following quantification with HTSeq.
  - [edgeR](#edger) - For differential exon usage (includes differential exon expression) following quantification with featureCounts
- Differential Bin and Junction Usage.
  - [ASpli](#aspli) - Differential usage of exonic and intronic bins and of junctions, and integration of the bin and junction signals.
- Differential Transcript Usage (DTU).
  - [DRIMSeq](#drimseq) - Filtering of genes and features prior to DTU.
  - [DEXSeq](#dexseq-1) - For differential transcript usage analysis following Salmon pseudo-alignment and quantification.
  - [IsoformSwitchAnalyzeR](#isoformswitchanalyzer) - For isoform switch analysis following Salmon pseudo-alignment.
- Event-based Differential Splicing analysis.
  - [rMats](#rmats) - Designed for detection of differential alternative splicing from replicate RNA-Seq data.
  - [SUPPA2](#suppa2) - Differential splicing analysis across multiple conditions at local event based and transcript isoform level following Salmon pseuodo-alignment and quantification.
- Workflow reporting and genomes
  - [Gene annotation](#gene-annotation) - Gene names and biotypes from the GTF, and copies of the results tables with them
  - [Reference genome files](#reference-genome-files) - Saving reference genome indices/files
  - [Pipeline information](#pipeline-information) - Report metrics generated during the workflow execution

## Preprocessing

### cat

<details markdown="1">
<summary>Output files</summary>

- `fastq/`
  - `*.merged.fastq.gz`: If `--save_merged_fastq` is specified, concatenated FastQ files will be placed in this directory.

</details>

If multiple libraries/runs have been provided for the same sample in the input samplesheet (e.g. to increase sequencing depth) then these will be merged at the very beginning of the pipeline in order to have consistent sample naming throughout the pipeline. Please refer to the [usage documentation](https://nf-co.re/rnaseq/usage#samplesheet-input) to see how to specify these samples in the input samplesheet.

### FastQC

<details markdown="1">
<summary>Output files</summary>

- `fastqc/`
  - `*_fastqc.html`: FastQC report containing quality metrics.
  - `*_fastqc.zip`: Zip archive containing the FastQC report, tab-delimited data file and plot images.

:::note
The FastQC plots in this directory are generated relative to the raw, input reads. They may contain adapter sequence and regions of low quality. To see how your reads look after adapter and quality trimming please refer to the FastQC reports in the `trimgalore/fastqc/` directory.
:::

</details>

[FastQC](http://www.bioinformatics.babraham.ac.uk/projects/fastqc/) gives general quality metrics about your sequenced reads. It provides information about the quality score distribution across your reads, per base sequence content (%A/T/G/C), adapter contamination and overrepresented sequences. For further reading and documentation see the [FastQC help pages](http://www.bioinformatics.babraham.ac.uk/projects/fastqc/Help/).

![MultiQC - FastQC sequence counts plot](images/mqc_fastqc_counts.png)

![MultiQC - FastQC mean quality scores plot](images/mqc_fastqc_quality.png)

![MultiQC - FastQC adapter content plot](images/mqc_fastqc_adapter.png)

:::note
The MultiQC report has a "FastQC (raw)" section for the input reads and a "FastQC (trimmed)" section for the reads after Trim Galore. `--skip_fastqc` leaves out the first, and `--skip_trimming` or `--skip_trimgalore_fastqc` the second.
:::

### TrimGalore

<details markdown="1">
<summary>Output files</summary>

- `trimgalore/`
  - `*.fq.gz`: If `--save_trimmed` is specified, FastQ files **after** adapter trimming will be placed in this directory.
  - `*_trimming_report.txt`: Log file generated by Trim Galore.
  - `*_trimming_report.json`: Trimming statistics in JSON format, which MultiQC reads.
- `trimgalore/fastqc/`
  - `*_fastqc.html`: FastQC report containing quality metrics for read 1 (_and read2 if paired-end_) **after** adapter trimming.
  - `*_fastqc.zip`: Zip archive containing the FastQC report, tab-delimited data file and plot images.

</details>

[Trim Galore](https://github.com/FelixKrueger/TrimGalore) trims adapter sequence and low-quality bases from FastQ files, detecting the adapter automatically, and runs FastQC on the trimmed reads. It also trims 3' poly-G tails from all reads when enough of the first million reads end in a run of Gs. `--clip_r1`, `--clip_r2`, `--three_prime_clip_r1`, `--three_prime_clip_r2` and `--trim_nextseq` set its trimming options, `--skip_poly_g_trimming` turns off its poly-G trimming, `--skip_trimgalore_fastqc` skips its FastQC, and `--skip_trimming` skips trimming altogether.

:::note
The pipeline sets Trim Galore's `--cores` to the task's CPUs minus 4 for paired-end data, or minus 3 for single-end data, kept between 1 and 8. At `--cores 1` Trim Galore runs on a single thread. At `--cores N` of 2 or more, trimming runs up to N+4 threads and the bundled FastQC then runs N+4.
:::

![MultiQC - cutadapt trimmed sequence length plot](images/mqc_cutadapt_trimmed.png)

## Alignment and quantification

### STAR and Salmon

<details markdown="1">
<summary>Output files</summary>

- `star_salmon/`
  - `*.Aligned.out.bam`: If `--save_align_intermeds` is specified the original BAM file containing read alignments to the reference genome will be placed in this directory.
  - `*.Aligned.toTranscriptome.out.bam`: If `--save_align_intermeds` is specified the original BAM file containing read alignments to the transcriptome will be placed in this directory.
- `star_salmon/log/`
  - `*.SJ.out.tab`: File containing filtered splice junctions detected after mapping the reads.
  - `*.Log.final.out`: STAR alignment report containing the mapping results summary.
  - `*.Log.out` and `*.Log.progress.out`: STAR log files containing detailed information about the run. Typically only useful for debugging purposes.
- `star_salmon/unmapped/`
  - `*.fastq.gz`: If `--save_unaligned` is specified, FastQ files containing unmapped reads will be placed in this directory.

</details>

[STAR](https://github.com/alexdobin/STAR) is a read aligner designed for splice aware mapping typical of RNA sequencing data. STAR stands for *S*pliced *T*ranscripts *A*lignment to a *R*eference, and has been shown to have high accuracy and outperforms other aligners by more than a factor of 50 in mapping speed, but it is memory intensive. Using `--aligner star_salmon` is the default alignment and quantification option.

[Salmon](https://salmon.readthedocs.io/en/latest/salmon.html) from [Ocean Genomics](https://oceangenomics.com/) is a tool for wicked-fast transcript quantification from RNA-seq data. It requires a set of target transcripts (either from a reference or de-novo assembly) in order to perform quantification. All you need to run Salmon is a FASTA file containing your reference transcripts and a set of FASTA/FASTQ/BAM file(s) containing your reads. The transcriptome-level BAM files generated by STAR are provided to Salmon for downstream quantification. You can of course also provide FASTQ files directly as input to Salmon in order to pseudo-align and quantify your data by providing the `--pseudo_aligner salmon` parameter. The results generated by the pipeline are exactly the same whether you provide BAM or FASTQ input so please see the [Salmon](#salmon) results section for more details.

The STAR section of the MultiQC report shows a bar plot with alignment rates: good samples should have most reads as _Uniquely mapped_ and few _Unmapped_ reads.

![MultiQC - STAR alignment scores plot](images/mqc_star.png)

### featureCounts

<details markdown="1">
<summary>Output files</summary>

- `subread/featurecounts/`
  - `*featureCounts.txt`: Counts of reads mapping to features.
  - `*featureCounts.txt.summary`: Summary log file for MultiQC.

</details>

This workflow uses [featureCounts](https://academic.oup.com/bioinformatics/article/30/7/923/232889) following STAR alignment if users choose edgeR for differential exon usage with the `--aligner star` or `--aligner star_salmon` and `--edger_exon` parameters. [featureCounts](https://academic.oup.com/bioinformatics/article/30/7/923/232889) from the Subread package is a quantification tool used to summarise reads over genomic features. In this case we count the number of reads overlapping each exon for each each gene before using edgeR for differential exon usage.

### DEXSeq Count (HTSeq)

<details markdown="1">
<summary>Output files</summary>

- `dexseq_exon/counts/`
  - `*.clean.count.txt`: Counts of reads mapping to features.

</details>

This workflow uses DEXSeq count which under the hood uses some functionality from [HTSeq](https://htseq.readthedocs.io/en/master/) following STAR alignment if users choose DEXSeq Exon for differential exon usage with the `--aligner star` or `--aligner star_salmon` and `--dexseq_exon` parameters. DEXSeq count is a python script shipped with the [DEXSeq](https://bioconductor.org/packages/devel/bioc/vignettes/DEXSeq/inst/doc/DEXSeq.html) package which uses parts of the [HTSeq](https://htseq.readthedocs.io/en/master/) Python package functionality to count the number of reads which overlap with exon counting bins.

## Alignment post-processing

The pipeline has been written in a way where all the files generated downstream of the alignment are placed in the same directory as specified by `--aligner` e.g. if `--aligner star_salmon` is specified then all the downstream results will be placed in the `star_salmon/` directory. If `--aligner star` is specified then all the downstream results will be placed in the `star` directory. And if `--pseudo-aligner salmon` is provided all tools downstream of Salmon will be placed in the `salmon` directory. This means that results won't be overwritten if portions of the pipeline are specified which duplicate downstream analysis (e.g. if `--aligner star_salmon` and `--pseudo-aligner salmon` are both specified). The pipeline can therefore be used for benchmarking between alignment algorithms if required.

### SAMtools

<details markdown="1">
<summary>Output files</summary>

- `<ALIGNER>/`
  - `<SAMPLE>_sorted.bam`: The coordinate sorted genome BAM file of each sample.
  - `<SAMPLE>_sorted.bam.bai`: The BAI index of the sorted genome BAM file, or `<SAMPLE>_sorted.bam.csi` with `--bam_csi_index`.
- `<ALIGNER>/samtools_stats/`
  - `<SAMPLE>.flagstat`, `<SAMPLE>.idxstats` and `<SAMPLE>.stats`: SAMtools statistics of the alignments.

</details>

The genome BAM files, from STAR or from the samplesheet, are sorted by coordinate and indexed with [SAMtools](http://samtools.sourceforge.net/), which also reports their read mapping statistics.

When the samplesheet gives transcriptome BAM files and there are no genome BAM files, the statistics in `<ALIGNER>/samtools_stats/` are of the transcriptome BAM files, so they count reads per transcript rather than per chromosome. These BAM files are only sorted to make the statistics, and no sorted BAM file is published.

![MultiQC - SAMtools alignment scores plot](images/mqc_samtools_mapped.png)

![MultiQC - SAMtools mapped reads per contig plot](images/mqc_samtools_idxstats.png)

## Other steps

### MISO

<details markdown="1">
<summary>Output files</summary>

- `misopy/`
  - `index/` : Directory containing MISO index files.
  - `miso_data/` : Directory containing MISO data files.
  - `sashimi/` : Directory containing Sashimi plots.
  - `miso_settings.txt` : Settings used to generate the Sashimi plots.

</details>

[MISO](https://miso.readthedocs.io/en/fastmiso/index.html#what-is-miso) (Mixture-of-Isoforms) is a probabilistic framework that quantitates the expression level of alternatively spliced genes from RNA-Seq data, and identifies differentially regulated isoforms or exons across samples. MISO comes with a built-in utility, [sashimi_plot](https://miso.readthedocs.io/en/fastmiso/sashimi.html), for visualizing its output and for plotting raw RNA-Seq read densities along exons and junctions.

### BEDTools and bedGraphToBigWig

<details markdown="1">
<summary>Output files</summary>

- `<ALIGNER>/bigwig/`
  - `*.forward.bigWig`: bigWig coverage file relative to genes on the forward DNA strand.
  - `*.reverse.bigWig`: bigWig coverage file relative to genes on the reverse DNA strand.

</details>

The [bigWig](https://genome.ucsc.edu/goldenpath/help/bigWig.html) format is an indexed binary format useful for displaying dense, continuous data in Genome Browsers such as the [UCSC](https://genome.ucsc.edu/cgi-bin/hgTracks) and [IGV](http://software.broadinstitute.org/software/igv/). This mitigates the need to load the much larger BAM files for data visualisation purposes which will be slower and result in memory issues. The bigWig format is also supported by various bioinformatics software for downstream processing such as meta-profile plotting.

## Quality control

### featureCounts

<details markdown="1">
<summary>Output files</summary>

- `<ALIGNER>/featurecounts/`
  - `*.featureCounts.txt`: featureCounts biotype-level quantification results for each sample.
  - `*.featureCounts.txt.summary`: featureCounts summary file containing overall statistics about the counts.
  - `*_mqc.tsv`: MultiQC custom content files used to plot biotypes in report.

</details>

[featureCounts](http://bioinf.wehi.edu.au/featureCounts/) from the [Subread](http://subread.sourceforge.net/) package is a quantification tool used to summarise the mapped read distribution over genomic features such as genes, exons, promotors, gene bodies, genomic bins and chromosomal locations. We can also use featureCounts to count overlaps with different classes of genomic features. This provides an additional QC to check which features are most abundant in the sample, and to highlight potential problems such as rRNA contamination.

![MultiQC - featureCounts biotypes plot](images/mqc_featurecounts_biotype.png)

### RSeQC

<details markdown="1">
<summary>Output files</summary>

- `<ALIGNER>/rseqc/infer_experiment/`
  - `*.infer_experiment.txt`: If `--strand_check` is specified, or for a genome BAM sample set to `auto`, the fraction of reads explained by each strand, from RSeQC infer_experiment.py.
- `<ALIGNER>/rseqc/junction_saturation/`
  - `*.junctionSaturation_plot.pdf`: Unless `--skip_junction_saturation` is specified, the known, novel and all splice junctions RSeQC junction_saturation.py finds in growing subsets of the reads of each genome BAM file.
  - `*.junctionSaturation_plot.r`: The R script that draws the plot, with its numbers, which MultiQC reads.

</details>

[RSeQC](https://rseqc.sourceforge.net/) infer_experiment.py samples reads from the genome BAM file and compares their orientation with the strand of the genes they overlap. With `--strand_check`, its result is compared with the strandedness each sample was analysed with, given in the samplesheet or inferred with Salmon for an `auto` sample, which is `unstranded` where Salmon could not call it. For a genome BAM sample set to `auto` the strandedness was inferred from this same report, so the table only shows whether it could be called. The comparison is shown in the Strandedness Checks table of the MultiQC report, where a fail means that the two disagree or that RSeQC could not determine the strandedness. An undetermined strandedness can be a sign of genomic DNA contamination.

### MultiQC

<details markdown="1">
<summary>Output files</summary>

- `multiqc/`
  - `multiqc_report.html`: a standalone HTML file that can be viewed in your web browser.
  - `multiqc_data/`: directory containing parsed statistics from the different tools used in the pipeline.
  - `multiqc_plots/`: directory containing static images from the report in various formats.

</details>

[MultiQC](http://multiqc.info) is a visualization tool that generates a single HTML report summarising all samples in your project. Most of the pipeline QC results are visualised in the report and further statistics are available in the report data directory.

Results generated by MultiQC collate pipeline QC from supported tools e.g. FastQC. FastQC has separate sections for the raw and the trimmed reads, and the General Statistics table groups the two reads of a paired-end sample under the sample. The pipeline has special steps which also allow the software versions to be reported in the MultiQC output for future traceability. For more information about how to use MultiQC reports, see <http://multiqc.info>.

The splicing analyses write a row per event, intron, exon bin or transcript, which is too much for MultiQC to read, so the pipeline summarises their result tables itself. The summaries are in a Splicing section after the QC sections, followed by SUPPA2 and LeafCutter sections for the plots specific to those tools, and only the analyses that ran appear in them. Each part has a help panel on how to read it.

General Statistics gets these columns per sample:

- STAR "Annotated Splices": the percentage of the splices STAR found that are annotated junctions. Below about 95% suggests the genome and annotation do not match.
- DEXSeq "Reads in Exon Bins": the approximate percentage of the reads `dexseq_count` counted into exon bins. Low values usually mean the wrong strandedness or a mismatched annotation.
- LeafCutter "Junction Reads": the reads on the introns of the LeafCutter clusters, which `leafcutter_ds` compares with `--leafcutter_ds_min_coverage`.
- STAR "Spliced Reads": the spliced reads of each sample, in millions. No validated minimum exists; the RSeQC Junction Saturation section shows whether junction detection has levelled off at the depth of each sample.
- Hidden columns: the SUPPA2 events with a PSI value, the LeafCutter introns detected, and the LeafCutter reads left without a strand in unstranded samples, highlighted above 5%.

The Splicing section has these parts, in this order:

- Design and Depth: one line with the samples per contrast, the limit on permutation checks with 2 vs 2 samples, any LeafCutter settings below its defaults and the spliced reads per sample, followed by the published evidence that applies to such a design, where there is any.
- Design Check: one row for each contrast and analysis that ran, with whether the analysis cannot run as configured, runs below the guidance in its documentation or published evaluations, or meets the tool requirements (which does not mean the contrast is adequately powered), what to change and the published evidence that applies.
- Differential Splicing: the features each analysis called significant in each contrast, one column per analysis, at gene level where the analysis has one. Counts are not comparable across columns. Feature-level counts, the second quantification route, the numbers tested and the median effect size of the significant calls (|log2 fold change|, |dPSI|, |IncLevelDifference| or |dIF|) are hidden columns. A contrast that tests the same comparison as another in reverse is marked, here and in the plots, as it is not an independent finding.
- Method Agreement: the genes called significant by at least two independent lines of evidence in each contrast, counting analyses built on the same quantification once (transcript abundances: DEXSeq DTU, IsoformSwitchAnalyzeR and SUPPA2; exon counts: DEXSeq DEU and edgeR; junction reads: rMATS and LeafCutter; and ASpli on its own), with the analyses that call them from both quantification routes. Reverse contrasts are left out.
- P-value Distributions (Diagnostic): the p-values of the features each analysis with at least 100 tested features tested, a check on the power and calibration of the tests. The description lists the analyses that are left out and why.

The SUPPA2 section has these parts:

- PSI PCA: the first two principal components of the PSI of the local events, computed as in [psichomics](https://bioconductor.org/packages/psichomics), coloured by condition, with a tab per quantification route. `--skip_psi_pca` turns it off, along with the `psi_pca/` tables.
- PSI PCA: Top Events: the 10 events with the largest contribution to PC1 and PC2 in each route, with their gene and event type.
- PSI Concordance: how closely the PSI values of each pair of samples agree. Samples of the same condition should agree most.
- Significant Events: the significant local events of each contrast by event type and by whether the PSI is higher or lower in the treatment, with a second tab of the percentage of the tested events of each type for the types with at least 10 significant events.

The LeafCutter section has one part:

- Cluster Test Outcomes: whether each intron cluster was tested, and if not why, with the LeafCutter settings the pipeline ran with.

The rMATS module of MultiQC, in versions that include it, shows the rMATS sections after the LeafCutter section.

The rMATS read outcomes of each BAM file and the summary of each contrast are passed to MultiQC for that module.

## Pseudo-alignment and quantification

### Salmon

<details markdown="1">
<summary>Output files</summary>

- `salmon/tximport/`
  - `salmon.merged.gene_counts.tsv`: Matrix of gene-level raw counts across all samples.
  - `salmon.merged.gene_tpm.tsv`: Matrix of gene-level TPM values across all samples.
  - `salmon.merged.gene_counts_scaled.tsv`: Matrix of gene-level scaled counts across all samples.
  - `salmon.merged.gene_counts_length_scaled.tsv`: Matrix of gene-level length-scaled counts across all samples.
  - `salmon.merged.gene_lengths.tsv`: Matrix of gene-level effective lengths across all samples.
  - `salmon.merged.transcript_counts.tsv`: Matrix of isoform-level raw counts across all samples.
  - `salmon.merged.transcript_tpm.tsv`: Matrix of isoform-level TPM values across all samples.
  - `salmon.merged.transcript_counts_scaled.tsv`: Matrix of isoform-level scaled counts (scaledTPM) across all samples.
  - `salmon.merged.transcript_counts_dtu_scaled.tsv`: Matrix of isoform-level dtu-scaled counts (dtuScaledTPM) across all samples.
  - `salmon.merged.transcript_lengths.tsv`: Matrix of isoform-level effective lengths across all samples.
  - `salmon.merged.gene.SummarizedExperiment.rds`: SummarizedExperiment object of the gene-level counts, scaled counts, length-scaled counts, lengths and TPM, with the samplesheet as colData.
  - `salmon.merged.transcript.SummarizedExperiment.rds`: SummarizedExperiment object of the isoform-level counts, scaled counts, dtu-scaled counts, lengths and TPM, with the samplesheet as colData.
  - `salmon.merged.tx2gene_augmented.tsv`: Transcript to gene table tximport used, with any quantified transcripts missing from the annotation added as their own genes.
  - `tximport.tx2gene.tsv`: Transcript to gene table built from the GTF, using the attribute that matches the Salmon transcript IDs.
  - `salmon.merged.{gene,transcript}.R_sessionInfo.log`: R session information of the SummarizedExperiment steps.
  - `suppa_tpm.txt`: Tab-delimited file containing TPM normalised counts formatted for SUPPA downstream analysis, written when SUPPA runs without `--suppa_tpm`.
- `salmon/<SAMPLE>/`
  - `aux_info/`: Auxiliary info e.g. versions and number of mapped reads.
  - `cmd_info.json`: Information about the Salmon quantification command, version and options.
  - `lib_format_counts.json`: Number of fragments assigned, unassigned and incompatible.
  - `libParams/`: Contains the file `flenDist.txt` for the fragment length distribution.
  - `logs/`: Contains the file `salmon_quant.log` giving a record of Salmon's quantification.
  - `quant.genes.sf`: Salmon _gene-level_ quantification of the sample, including feature length, effective length, TPM, and number of reads.
  - `quant.sf`: Salmon _transcript-level_ quantification of the sample, including feature length, effective length, TPM, and number of reads.

</details>

As described in the [STAR and Salmon section](https://github.com/nf-core/rnasplice/blob/master/docs/output.md#star-and-salmon), you can choose to pseudo-align and quantify your data with [Salmon](https://salmon.readthedocs.io/en/latest/salmon.html) by providing the `--pseudo_aligner salmon` parameter.

To summarise Salmon results and produce gene and transcript level counts and normalised (TPM) values we use the [tximport](https://bioconductor.org/packages/release/bioc/html/tximport.html) R package. Like the [nf-core/rnaseq](https://github.com/nf-core/rnaseq) pipeline this workflow produces counts, as well as TPM normalised values at gene and transcript level, however it also provides scaled and dtu-scaled transcript counts which may be used for downstream splicing analysis. In particular, scaled, and dtu-scaled TPMs (see the `--dtu_txi dtuScaledTPM` or `--dtu_txi scaledTPM` parameter) can be chosen by users for DTU analysis with DRIMSeq filtering and DEXSeq as seen in this [workflow](https://f1000research.com/articles/7-952). Transcripts that are quantified but missing from the annotation are left out of the DRIMSeq input.

Although this workflow does not deal in differential gene expression we also produce gene level summarisations in TSV format and as a SummarizedExperiment object if users wish to progress to differential gene expression independently. The transcript to gene table tximport used is written as `salmon.merged.tx2gene_augmented.tsv`.

When SUPPA runs without `--suppa_tpm`, this workflow will also produce a `suppa_tpm.txt` which is a tab delimitated text file of TPM normalised counts formatted for SUPPA analysis.

:::note
As described by the [nf-core/rnaseq](https://github.com/nf-core/rnaseq) pipeline: "The default Salmon parameters and a k-mer size of 31 are used to create the index. As [documented here](https://salmon.readthedocs.io/en/latest/salmon.html#preparing-transcriptome-indices-mapping-based-mode) and [discussed here](https://github.com/COMBINE-lab/salmon/issues/482#issuecomment-583799668), a k-mer size off 31 works well with reads that are 75bp or longer".
:::

:::note
As described by the [nf-core/rnaseq](https://github.com/nf-core/rnaseq) pipeline: "Transcripts with large inferential uncertainty won't be assigned the exact number of reads reproducibly, every time Salmon is run. Read more about this on the [nf-core/rnaseq](https://github.com/nf-core/rnaseq/issues/585) and [salmon](https://github.com/COMBINE-lab/salmon/issues/613) Github repos".
:::

## Splicing quantification

### Leafcutter

<details markdown="1">
<summary>Output files</summary>

- [`leafcutter`](https://davidaknowles.github.io/leafcutter/): Leafcutter quantifies RNA splicing variation using short-read RNA-seq data. The core idea is to leverage spliced reads (reads that span an intron) to quantify (differential) intron usage across samples.
  - `*junc`: all junctions found in each sample and their abundances. For an unstranded library the strand of each junction comes from the splice motif and the annotation rather than from an aligner `XS` tag, which makes the clusters differ slightly from LeafCutter's documented STAR route, see [usage](usage.md#leafcutter).
  - `*.strand_summary.tsv`: for an unstranded library only, the number of junctions, and of the reads spanning them, that were already stranded by an `XS` tag, were stranded from the splice motif or the annotation, or were left without a strand, which the clustering discards. The percentage of the reads left without a strand is shown per sample in the hidden "Reads Strandless" LeafCutter column of the MultiQC General Statistics table.
  - `*numers.counts.gz`: Each column corresponds to a different sample (original bam file) and each row to an intron, which are identified as `chromosome:intron_start:intron_end:cluster_id`. This is the file to use for downstream analysis. The chromosome names are those LeafCutter can handle, and can differ from those of the genome: each `:` becomes `_`, as in the HLA contigs of GRCh38 analysis sets, and `chr` is prefixed to the names that do not contain it, so Ensembl `1` is `chr1` and GENCODE `GL000009.2` is `chrGL000009.2`. The same names are used in the other LeafCutter tables, while the junction files keep those of the genome.
  - `*counts.gz`: Same than before but with the ratio of that event.
  - `{contrast}_cluster_significance.txt`: one row per cluster with the result of the differential splicing test between the two conditions of the contrast: `status` (`Success` or the reason the cluster was not tested), the log likelihood ratio, degrees of freedom, p-value, Benjamini-Hochberg adjusted p-value, and the genes whose exons the cluster overlaps.
  - `{contrast}_effect_sizes.txt`: one row per intron with its effect size (`logef_{treatment}`), its estimated PSI in each condition, and `deltapsi_{treatment}`, the PSI of the treatment minus that of the control.

</details>

The differential splicing outputs are written for each contrast in which both conditions have enough samples, see [usage](usage.md#leafcutter).

## Differential Exon Usage (DEU)

### DEXSeq

<details markdown="1">
<summary>Output files</summary>

- `dexseq_exon/results/`
  - `{contrast}.dexseq.dataset.rds`: DEXSeqDataSet R object.
  - `{contrast}.dexseq.results.rds`: DEXSeqResults R object following DEXSeq::DEXSeqResults containing results.
  - `{contrast}.dexseq.results.tsv`: TSV results table of DEXSeq DEU analysis featuring log2foldchanges and p-values etc.
  - `{contrast}.dexseq.gene_qvalues.rds`: DEXSeq R Object following DEXSeq::perGeneQValue containing q-values per gene.
  - `{contrast}.dexseq.gene_qvalues.tsv`: TSV file of the q-values in `{contrast}.dexseq.gene_qvalues.rds`.
  - `{contrast}.dexseq.model.txt`: The full and reduced models DEXSeq fitted, including any blocking variables.
  - `{contrast}.dexseq.plots.pdf` : PDF file of top _N_ genes from DEXSeq results.
  - `{contrast}.dexseq.{results,gene_qvalues}.annotated.tsv`: The same two tables with the gene name and biotype after `groupID`, see [Gene annotation](#gene-annotation).
- `dexseq_exon/annotation/`
  - `DEXSeq.gff`: GFF file used for DEXSeq DEU analysis converted from GTF input.
- `dexseq_exon/counts/`
  - `*.clean.count.txt`: Counts of reads mapping to features. (See DEXSeq Count (HTSeq) section above)

</details>

[DEXSeq](https://bioconductor.org/packages/devel/bioc/vignettes/DEXSeq/inst/doc/DEXSeq.html) is used to find differential exon usage. For each gene, [DEXSeq](https://bioconductor.org/packages/devel/bioc/vignettes/DEXSeq/inst/doc/DEXSeq.html) fits a generalized linear model with the formula `~sample + exon + condition:exon` and compares it to the smaller null model `~ sample + exon` and this pipeline utilises these models as default. The `{contrast}.dexseq.dataset.rds` is a DEXSeqDataSet R object which contains slots with information regarding the tests DEXSeq performs internally for differential exon usage using these models. Please see [this](https://bioconductor.org/packages/release/bioc/vignettes/DEXSeq/inst/doc/DEXSeq.html#5_Testing_for_differential_exon_usage) for further details. The `{contrast}.dexseq.results.rds` output is a DEXSeqResults R object which summarize the full results contained within the DEXSeqDataSet object. The `{contrast}.dexseq.results.tsv` output is the `{contrast}.dexseq.results.rds` object saved out in TSV format for ease of access. It is also sometimes useful to understand what the FDR is at the gene level as `{contrast}.dexseq.results.tsv` and `{contrast}.dexseq.dataset.rds` results output only contain p-values and q-values on a per-exon level. Situations where this may be useful are when you may need to know the number of genes with at least one differentially used exon whilst controlling for FDR. Please see [this](https://bioconductor.org/packages/release/bioc/vignettes/DEXSeq/inst/doc/DEXSeq.html#101_Controlling_FDR_at_the_gene_level) for further details regarding controlling FDR at the gene level. Users can therefore download `{contrast}.dexseq.gene_qvalues.rds` which is an R object of gene level q-values - aggregating evidence from multiple tests to a gene level. `{contrast}.dexseq.gene_qvalues.tsv` is this same `{contrast}.dexseq.gene_qvalues.rds` object in TSV format.

Users may also wish to inspect the GFF file that DEXSeq creates prior to running DEXSeq count. This is completed using a python script which is shipped with DEXSeq. This GFF file `DEXSeq.gff` is saved with the `dexseq_exon/annotation/` folder.

Finally, as discussed above in the DEXSeq count section, users can inspect counts of reads mapping to features within the `dexseq_exon/counts/` folder used downstream as input to DEXSeq.

### edgeR

<details markdown="1">
<summary>Output files</summary>

- `edger/`
  - `edger_exon.tsv`: Exonic feature counts of all samples, joined from the per sample featureCounts tables.
  - `{contrast}.edger.diffsplice.expression.tsv`: Differential exon expression results, each exon tested on its own with the same model and contrast (edgeR::glmQLFTest).
  - `{contrast}.edger.diffsplice.results.tsv`: Differential exon usage results at the exon level, each exon tested against the other exons of its gene with edgeR::diffSpliceDGE.
  - `{contrast}.edger.diffsplice.simes.tsv`: Gene-level results, combining the exon-level p-values with the Simes method.
  - `{contrast}.edger.diffsplice.gene.tsv`: Gene-level results of the F (or likelihood ratio) test.
  - `{contrast}.edger.diffsplice.{results,simes,gene}.pdf`: edgeR::plotSpliceDGE plots of the top genes (`--n_edger_plot`) of each results table.
  - `{contrast}.edger.bcv.png`: Biological coefficient of variation plot of the estimated dispersions.
  - `{contrast}.DGEList.edger.rds`: DGEList R object after filtering, normalisation and dispersion estimation.
  - `{contrast}.DGEGLM.edger.rds`: DGEGLM R object following edgeR::glmQLFit. A contrast without blocking variables is fitted on all the samples, so these objects are the same for every such contrast. A contrast with blocking variables is fitted on the samples of its two conditions only, so its objects are its own.
  - `{contrast}.DGELRT.expression.edger.rds`: DGELRT R object following edgeR::glmQLFTest.
  - `{contrast}.DGELRT.edger.rds`: DGELRT R object following edgeR::diffSpliceDGE.
  - `{contrast}.edger.model.txt`: The model formula.
  - `{contrast}.R_sessionInfo.log`: R session information.
  - `{contrast}.*.annotated.tsv`: The same result tables with the gene name and biotype after `Geneid`, see [Gene annotation](#gene-annotation).

</details>

[edgeR](https://bioconductor.org/packages/release/bioc/html/edgeR.html) is a Bioconductor R package typically used for differential gene expression, which can also test for differential exon usage. The exon counts of all samples, or of the samples of its two conditions for a contrast with blocking variables, are filtered with edgeR::filterByExpr, normalised and fitted with edgeR::glmQLFit, and for each contrast edgeR::glmQLFTest tests every exon for differential expression, while edgeR::diffSpliceDGE tests every exon against the other exons of its gene. The result tables are sorted by p-value: `{contrast}.edger.diffsplice.expression.tsv` and `{contrast}.edger.diffsplice.results.tsv` at the exon level, and `{contrast}.edger.diffsplice.simes.tsv` and `{contrast}.edger.diffsplice.gene.tsv` at the gene level, with the Simes method and the F test respectively.

## Differential Bin and Junction Usage

### ASpli

<details markdown="1">
<summary>Output files</summary>

- `aspli/counts/`
  - `aspli.settings.tsv`: Library type, strand mode, minimum read length (and whether it was given or estimated), the counting options and the order of the conditions the samples were counted with.
  - `aspli.{gene,bin,junction}_counts.tsv`: Read counts of each sample over the genes, bins and junctions.
  - `aspli.{e1i,ie2}_counts.tsv`: Read counts of each sample over the exon-intron (`e1i`) and intron-exon (`ie2`) boundaries of the intron bins.
  - `aspli.junctions.{pir,pju}.tsv`: Percent intron retention (PIR) and percent junction usage (PJU) of each junction, per condition.
  - `aspli.ir.pir.tsv`, `aspli.{alt,es}.psi.tsv`: PIR of the intron retention bins, and percent spliced in (PSI) of the alternative splice site and exon skipping bins, computed from junction counts.
  - `aspli.{features,gbcounts,jcounts}.rds`: The `ASpliFeatures`, `ASpliCounts` and `ASpliAS` R objects.
- `aspli/{contrast}/`
  - `{contrast}.genes_de.tsv`: Differential gene expression.
  - `{contrast}.bins_du.tsv`: Differential bin usage.
  - `{contrast}.{locale,anchor}_junctions.tsv`, `{contrast}.{locale,anchor}_clusters.tsv`: Differential junction usage of junctions sharing a splice site (`locale`) and of junctions against their flanking intron (`anchor`), per junction and per cluster.
  - `{contrast}.{ir,es,alt}_junctions.tsv`: Differential usage of the junctions supporting the intron retention, exon skipping and alternative splice site bins.
  - `{contrast}.splicing_report_{bins,locale,anchor}.tsv`: The splicing report, which joins the bin, locale and anchor results with the junctions that support them.
  - `{contrast}.integrated_signals.tsv`: The regions where the bin, junction and anchor signals that pass the `integrateSignals` filters overlap.
  - `{contrast}_integrated_signals/integratedSignals.html`: Interactive HTML table of the integrated signals. Open it from inside its folder, as it loads its libraries from `integratedSignals_files/`.
  - `{contrast}.aspli_du.rds`: List of the `ASpliDU`, `ASpliJDU`, `ASpliSplicingReport` and `ASpliIntegratedSignals` R objects.

The `symbol` column of the ASpli tables holds the gene name of each gene, from the [gene annotation table](#gene-annotation), so it follows `--gtf_extra_attributes` as the annotated copies do. A gene with no name keeps its gene ID.

</details>

[ASpli](https://bioconductor.org/packages/ASpli) splits the genes of the GTF into exonic and intronic bins, counts reads over genes, bins and junctions, and tests each contrast for differential bin and junction usage with edgeR. It then integrates the bin and junction signals of each region. The reads are counted once for all the contrasts. Log fold changes are treatment over control, and `dPIR` is treatment minus control. `dParticipation` in the locale tables is the change in the junction with the highest participation, so its sign does not follow the contrast. See the [ASpli vignette](https://bioconductor.org/packages/release/bioc/vignettes/ASpli/inst/doc/ASpli.pdf) for a description of every column.

## Differential Transcript Usage (DTU)

### DRIMSeq

<details markdown="1">
<summary>Output files</summary>

- `salmon/dexseq_dtu/`
  - `filter/drimseq/`
    - `dmDSdata.rds`: A DRIMSeq R Object containing filtered normalised counts table used as input for DEXSeq analysis.

</details>

[DRIMSeq](https://rdrr.io/bioc/DRIMSeq/man/dmFilter.html) is a standalone DTU analysis tool, however, we only use it as a filtering step within this workflow. It initially takes as input counts table from tximport, and returns a DRIMSeq R Object (following DRIMSeq::dmFilter function) containing filtered normalised counts table used as input for DEXSeq analysis.

### DEXSeq

<details markdown="1">
<summary>Output files</summary>

- `salmon/dexseq_dtu/`
  - `results/dexseq/`
    - `{contrast}.dexseq.dataset.rds`: DEXSeqDataSet R object.
    - `{contrast}.dexseq.results.rds`: DEXSeqResults R object following DEXSeq::DEXSeqResults containing results.
    - `{contrast}.dexseq.results.tsv`: TSV results table of DEXSeq DTU analysis featuring log2foldchanges and p-values etc.
    - `{contrast}.dexseq.gene_qvalues.rds`: DEXSeq R Object following DEXSeq::perGeneQValue containing q-values per gene.
    - `{contrast}.dexseq.gene_qvalues.tsv`: TSV file of the q-values in `{contrast}.dexseq.gene_qvalues.rds`.
    - `{contrast}.dexseq.model.txt`: The full and reduced models DEXSeq fitted, including any blocking variables.
    - `{contrast}.dexseq.{results,gene_qvalues}.annotated.tsv`: The same two tables with the gene name and biotype after `groupID`, see [Gene annotation](#gene-annotation).
  - `stager/`
    - `stageRTx.{contrast}.rds`: stageRTx R object.
    - `getAdjustedPValues.{contrast}.rds`: R object following stageR::getAdjustedPValues - transcript and gene level adjusted p-values.
    - `getAdjustedPValues.{contrast}.tsv`: TSV with transcript and gene level adjusted p-values.
    - `getAdjustedPValues.{contrast}.annotated.tsv`: The same table with the gene name and biotype after `geneID`.

</details>

[DEXSeq](https://bioconductor.org/packages/devel/bioc/vignettes/DEXSeq/inst/doc/DEXSeq.html). As described above in the DEU section, DEXSeq is a tool created for differential exon usage. However, it can also be run on estimated transcript counts for differential transcript usage. This pipeline follows the following [workflow](https://f1000research.com/articles/7-952) which you can read for more details. As in the DEU DEXSeq we utilise the following default models: `~sample + exon + condition:exon` comparing to the smaller null model `~ sample + exon`. We use the word `exon` here as DEXSeq was designed originally for DEU, however users can read this instead as `transcript` for this DTU analysis.

The `{contrast}.dexseq.dataset.rds` is a DEXSeqDataSet R object which contains slots with information regarding the tests DEXSeq performs internally for differential transcript usage using these models. The `{contrast}.dexseq.results.rds` output is a DEXSeqResults R object which summarize the full results contained within the DEXSeqDataSet object. The `{contrast}.dexseq.results.tsv` output is the `{contrast}.dexseq.results.rds` object saved out in TSV format for ease of access. It is also sometimes useful to understand what the FDR is at the gene level as `{contrast}.dexseq.results.tsv` and `{contrast}.dexseq.results.rds` results output only contain p-values and q-values on a per-transcript level. Users can therefore download `{contrast}.dexseq.gene_qvalues.rds` which is an R object of gene level q-values - aggregating evidence from multiple tests to a gene level. `{contrast}.dexseq.gene_qvalues.tsv` is this same `{contrast}.dexseq.gene_qvalues.rds` object in TSV format.

Finally, this portion of the pipeline will run [stageR](https://bioconductor.org/packages/release/bioc/html/stageR.html), a tool for stage wise analysis of high throughput expression data, following DEXSeq. This allows us to answer a two stage set of questions - the first is "Which set of genes show some evidence of DTU?" which we ask by running the DEXSeq screening step and the second "Which transcripts in those identified genes participate in DTU?" a secondary confirmation step. Outputs for stageR include `stageRTx.{contrast}.rds` an stageRTx R object which has p-value correction with stageWiseAdjustment with 5% target Overall FDR (alpha=0.05) and method="dtu" as default. The `getAdjustedPValues.{contrast}.rds` is an R object of results - a matrix with transcript and gene level adjusted p-values with gene and respective transcript level gene identifiers in the first two columns. `getAdjustedPValues.{contrast}.tsv` is a TSV file identical to `getAdjustedPValues.{contrast}.rds`. Finally, `getAdjustedPValues.{contrast}.tsv`, is the results from `getAdjustedPValues.{contrast}.rds` combined with the results from DEXSeq `{contrast}.dexseq.results.tsv`.

### IsoformSwitchAnalyzeR

<details markdown="1">
<summary>Output files</summary>

- `isoformswitchanalyzer/{contrast}/`
  - `results/`
    - `Control_vs_Treatment/`
      - `01_switch_plot_gene1.pdf`
      - `02_switch_plot_gene2.pdf`
      - `03_switch_plot_gene3.pdf`
    - `common_switch_consequences.pdf`
  - `isoformswitchanalyzer_isoformfeatures.csv`
  - `isoformswitchanalyzer_summary.csv`
  - `switchlist.rds`

</details>

If [IsoformSwitchAnalyzeR](https://www.bioconductor.org/packages/release/bioc/html/IsoformSwitchAnalyzeR.html) finds genes with isoform switches, it produces plots visualizing these switches. IsoformSwitchAnalyzeR runs once per contrast, in `isoformswitchanalyzer/{contrast}/`, so that the blocking variables of the contrast can enter the switch test as covariates. The switch plots are in a folder named `{control}_vs_{treatment}` if the contrast contains significant switches, and `common_switch_consequences.pdf` summarises the consequences of its switches. Further two .csv files are created, a summary and the main results. In the main results, `condition_1` is the control and `condition_2` the treatment, so `dIF` and the log2 fold changes are treatment minus control. The .rds of the main R list is also returned.

## Event-based analysis

### rMATS

<details markdown="1">
<summary>Output files</summary>

- `rmats/`
  - `prep/{sample}.rmats`: Splicing graph and candidate reads of each sample, the output of the rMATS prep step and the input of the post step.
  - `prep/{sample}_read_outcomes_by_bam.txt`: Number of reads of each sample used by rMATS, and how many were dropped for each reason (clipped, not paired, unexpected length and so on).
  - `bamlist/{condition}_bamlist.txt`: Comma separated list of the BAM files of each condition, as given to rMATS.
  - `{contrast}{_paired}.samples.tsv`: Table of the samples of the contrast, naming the sample behind each value of the per-sample rMATS columns (see [Which sample is which](#which-sample-is-which)).
  - `{contrast}{_paired}/*`: Folder containing the results of differential alternative splicing of the contrast in .txt files. A suffix `_paired` is added to the folder name if the contrast is tested with the paired model, with `--rmats_paired_stats` or because a blocking variable pairs its samples.
  - `{contrast}{_paired}.log`: Log file of the rMATS post step of the contrast.

</details>

[rMATS](https://github.com/Xinglab/rmats-turbo) is a tool which runs differential alternative splicing analysis on RNA-seq data. We implement the tool from BAM files after STAR alignment. The prep step reads each BAM file once, then the post step of each contrast detects and counts the splicing events from the `.rmats` files of its samples and tests them for differential splicing. Further details regarding rMATS output can be found [here](https://github.com/Xinglab/rmats-turbo/blob/v4.3.0/README.md#output), and these files are saved within the `{contrast}/` folder. With a single condition the contrast is named `{condition}_profiling` and the events are only counted, not tested.

#### Which sample is which

rMATS writes the per-sample values of its results as comma separated lists, and never names the samples. For example, a line of `treated_vs_control/SE.MATS.JC.txt` (columns trimmed, values illustrative):

```text
GeneID           geneSymbol  IJC_SAMPLE_1  SJC_SAMPLE_1  IJC_SAMPLE_2  SJC_SAMPLE_2  IncLevel1          IncLevel2          IncLevelDifference
ENSG00000147140  NONO        45,38,51      5,7,4         20,18,25      22,19,21      0.818,0.731,0.864  0.312,0.321,0.373  0.469
```

Two things tell you whose values these are:

- Group: the target (treatment) condition of the contrast is passed to rMATS as `--b1`, so it is `SAMPLE_1` (and `IncLevel1`), and the reference (control) condition is `--b2`, so it is `SAMPLE_2` (and `IncLevel2`). `IncLevelDifference` is the average of `IncLevel1` minus the average of `IncLevel2`, so it is treatment minus control, as in the SUPPA2 and DEXSeq results. In a single condition run there is only `SAMPLE_1`.
- Position: within each group, the values follow the order of the samples of the contrast in `{contrast}{_paired}.samples.tsv`, which is the order of the BAM files of its bam lists. A contrast paired by a blocking variable lists its samples in the order of that variable, and the `bamlist/` files of contrasts that share a condition overwrite each other, so use the samples table.

`{contrast}{_paired}.samples.tsv` spells this out, one row per sample:

```text
contrast            rmats_group  position  sample          condition  role       bam
treated_vs_control  SAMPLE_1     1         TREATMENT_REP1  treatment  target     TREATMENT_REP1_sorted.bam
treated_vs_control  SAMPLE_1     2         TREATMENT_REP2  treatment  target     TREATMENT_REP2_sorted.bam
treated_vs_control  SAMPLE_1     3         TREATMENT_REP3  treatment  target     TREATMENT_REP3_sorted.bam
treated_vs_control  SAMPLE_2     1         CONTROL_REP1    control    reference  CONTROL_REP1_sorted.bam
treated_vs_control  SAMPLE_2     2         CONTROL_REP2    control    reference  CONTROL_REP2_sorted.bam
treated_vs_control  SAMPLE_2     3         CONTROL_REP3    control    reference  CONTROL_REP3_sorted.bam
```

So the second value of `IncLevel1` above belongs to `TREATMENT_REP2`. The `role` is `profiling` in a single condition run. The table is written from the same inputs as the bam lists, so it always matches what rMATS ran on. With `--rmats_paired_stats` the rows with the same position are the pairs.

### SUPPA2

<details markdown="1">
<summary>Output files</summary>

- `salmon/suppa/`
  - `generate_events/per_isoform/` or `generate_events/per_local_event/`
    - `events.*`: Shows the relationship between each event and the transcripts that define that particular event.
    - `events_*.*`: Shows the relationship between each individual event type and the transcripts that define that particular event.
  - `generate_events/per_local_event/merged_events/`
    - `*.ioe`: The local events of every type in a single file, as used for the PSI calculation.
  - `psi_per_isoform/`
    - `suppa_isoform.psi`: Contains relative abundance value per sample for transcript isoforms.
  - `psi_per_local_event/`
    - `suppa_local.psi`: Contains relative abundance value per sample for local events.
  - `split_files/per_isoform/` or `split_files/per_local_event/` -`*.psi`: Contains relative abundance value per sample for each event (split by condition)
  - `split_files/tpms/`
    - `*.tpm`: Contains normalised TPM per sample (split by condition)
  - `diffsplice/per_isoform/` or `diffsplice/per_local_event/`
    - `{contrast}_*_diffsplice.dpsi`: Contains the information about which events are significantly differentially spliced in each pairwise comparison. The dPSI is the PSI of the treatment minus that of the control. SUPPA names the column `{level}_{control}-{level}_{treatment}_dPSI`, after its first and second condition, where `{level}` is `local` or `transcript`.
    - `{contrast}_*_diffsplice.psivec`: Contains the PSI values for all samples, either per replicate or the average PSI value per condition, averaging over the replicates.
    - `{local,transcript}_{contrast}.annotated.tsv`: The `*.dpsi` table with its first column named `event_id` and followed by the gene name and biotype, see [Gene annotation](#gene-annotation).
  - `clustergroups/`
    - `{local,transcript}_{contrast}_groups.txt`: The column ranges of the two conditions in the `*.psivec` file of each contrast, as given to the clustering.
  - `clusterevents/per_isoform/` or `clusterevents/per_local_event/`
    - `{contrast}_*_cluster.clustvec`: Contains the events, their mean psi values per condition, and the clusters association. If an event has no associated cluster, it will be assigned to -1.
    - `{contrast}_*_cluster_scores.log`: Containing information of the clusters found.
  - `psi_pca/`
    - `{star_salmon,salmon}.psi_pca.tsv`: The coordinates of each sample on the principal components of the local event PSI.
    - `{star_salmon,salmon}.psi_pca_variance.tsv`: The fraction of the variance each component explains, and the number of events the PCA used.
    - `{star_salmon,salmon}.psi_pca_loadings.tsv`: The loadings of each event on PC1 and PC2 and its contribution to them, ranked by the contribution to both.

</details>

[SUPPA2](https://github.com/comprna/SUPPA) is a tool for studying splicing events at a local and transcript level. There are numerous outputs for SUPPA and these will be saved in the folder of the aligner or pseudo aligner setting used. If `--pseudo_aligner salmon` is used they will be saved in the `salmon/suppa/` folder and if `--aligner star_salmon` has been used they will be saved in the `star_salmon/suppa/` folder. The subsequent results are separated into folders depending on the stage and type of analysis. `events.*` output is saved within the `generate_events/` folder under `per_isoform/` or `per_local_event/` depending on the type of analysis (transcript level or local). PSI values `suppa_isoform.psi` and `suppa_local.psi` are saved within `psi_per_isoform/` and `psi_per_local_event/` respectively. For more details on PSI calculation please see the SUPPA [documentation](https://github.com/comprna/SUPPA#psi-calculation-for-transcripts-and-events). Split files used for differential splicing analysis (PSI and TPM files split by condition), can also be accessed as output in the following folders - `split_files/per_isoform/` or `split_files/per_local_event/` and `split_files/tpms/`. Output from differential splicing analysis at a transcript isoform and local level can also be accessed (`*.dpsi`, `*.psivec`) within `diffsplice/per_isoform/` and `diffsplice/per_local_event/` respectively. Finally, clustering analysis output (`*.clustvec`, `*.log`) can be accessed within `clusterevents/per_isoform/` or `clusterevents/per_local_event/` folders.

The `psi_pca/` tables are a PCA of `suppa_local.psi` across samples, which the PSI PCA section of the MultiQC report plots. It follows [psichomics](https://bioconductor.org/packages/psichomics) and uses its `performPCA` and `calculateLoadingsContribution` functions. The PSI of an event in a sample is missing where the TPM of its transcripts sum to less than `--psi_pca_min_tpm` (1 by default), as psichomics does with `minReads` on junction reads. Events with missing PSI in more than `--psi_pca_missing_fraction` of the samples (5% by default, rounded) are left out, and the missing values of the others are replaced with the median PSI of the event. The PSI is centred and not scaled. The loadings table ranks the events by their contribution to PC1 and PC2, as `calculateLoadingsContribution` does. It needs at least 3 samples.

## Workflow reporting and genomes

### Gene annotation

<details markdown="1">
<summary>Output files</summary>

- `annotation/`
  - `{gtf}.gene_annotation.tsv`: One row per gene of the GTF, with the columns `gene_id`, `gene_name` and `gene_biotype`.
  - `{gtf}.transcript_annotation.tsv`: One row per transcript of the GTF, with the columns `transcript_id`, `gene_id`, `gene_name` and `gene_biotype`.

</details>

Most results tables identify genes by their ID only. The pipeline writes the gene name and biotype of every gene of the GTF to `annotation/` on every run, and writes a copy of the DEXSeq (DEU and DTU), stageR, edgeR and SUPPA dPSI tables with the gene name and biotype right after the gene ID column. These copies end in `.annotated.tsv` and sit next to the tables they are made from, which are left as they are. The count, TPM and PSI matrices are not annotated, so that they keep one ID column.

The tables are made from the gffread transcript table of the GTF. A gene with no `gene_name` in the GTF is named by its gene ID, and the biotype is read from `gene_biotype` (Ensembl) or `gene_type` (GENCODE). The attributes the gene ID and name are read from follow `--gtf_group_features` and `--gtf_extra_attributes`. In the annotated copies:

- Genes that DEXSeq aggregates (`ENSG00000147140+ENSG00000255591`) or SUPPA pools (`ENSG00000147140_and_ENSG00000255591`) get their names joined with the same separator (`NONO+AL590762.1`, `NONO_and_AL590762.1`).
- A gene ID that only differs from the GTF in its version suffix (`ENSG00000004961.15`) still gets its name.
- A gene that is not in the GTF gets `NA`, and every row of the table is kept.

The rMATS, LeafCutter and IsoformSwitchAnalyzeR tables already have gene names, and the ASpli tables have them in their `symbol` column.

### Reference genome files

<details markdown="1">
<summary>Output files</summary>

- `genome/`
  - `*.fa`, `*.fasta`, `*.gtf`, `*.gff`: If the `--save_reference` parameter is provided then all of the genome reference files will be placed in this directory.
  - `*.bed`: If the `--save_reference` parameter is provided together with `--strand_check`, or with a genome BAM samplesheet that has an `auto` sample, the BED12 gene model RSeQC reads, made from the GTF. It is also made for the junction saturation unless `--skip_junction_saturation` is specified.
- `genome/index/`
  - `star/`: Directory containing STAR indices.
  - `salmon/`: Directory containing Salmon indices.

</details>

A number of genome-specific files are generated by the pipeline because they are required for the downstream processing of the results. If the `--save_reference` parameter is provided then these will be saved in the `genome/` directory. It is recommended to use the `--save_reference` parameter if you are using the pipeline to build new indices so that you can save them somewhere locally. The index building step can be quite a time-consuming process and it permits their reuse for future runs of the pipeline to save disk space.

### Pipeline information

<details markdown="1">
<summary>Output files</summary>

- `pipeline_info/`
  - Reports generated by Nextflow: `execution_report.html`, `execution_timeline.html`, `execution_trace.txt` and `pipeline_dag.dot`/`pipeline_dag.svg`.
  - Reports generated by the pipeline: `pipeline_report.html`, `pipeline_report.txt` and `nf_core_rnasplice_software_mqc_versions.yml`. The `pipeline_report*` files will only be present if the `--email` / `--email_on_fail` parameters are used when running the pipeline.
  - Reformatted samplesheet files used as input to the pipeline: `samplesheet.valid.csv`.
  - Parameters used by the pipeline run: `params.json`.

</details>

[Nextflow](https://docs.seqera.io/platform-cloud/reports/overview) provides excellent functionality for generating various reports relevant to the running and execution of the pipeline. This will allow you to troubleshoot errors with the running of the pipeline, and also provide you with other information such as launch commands, run times and resource usage.
