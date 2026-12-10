# Output files and how to judge them

Everything the pipeline delivers is in `output/` (the test run: `test/data/output/`). Intermediate files are in
`tmp/` (see "Cleaning up" at the end). The numbers below are rough guides from typical iCLIP experiments,
not hard limits: compare your samples with each other and with the no-UV control.

## `quality_reports/` – start here

| File | What it is | What to look for |
|---|---|---|
| `multiqc_report.html` | FastQC, Flexbar, STAR, UMI-tools and Picard results for all samples in one page | Open this first. |
| `barcodes/<fastq>_barcodefreq.png` / `.tsv` | How often each experimental barcode occurs after the quality filter (paper 3.2.3). Expected barcodes are coloured | The expected barcodes should be the most frequent by far. Many reads with unexpected barcodes mean a wrong sample sheet or a library problem. |
| `fastqc/` | FastQC for raw reads (per FASTQ file) and for trimmed reads (per sample) | Raw reads: the first 15 nt (UMI + barcode) look "bad" in the per-base content plot, which is expected. Trimmed reads should be clean. |
| `rnaseq_metrics/<sample>.raw/.duprm.RnaSeqMetrics.txt` | Picard CollectRnaSeqMetrics before and after duplicate removal: where reads fall (coding, UTR, intron, intergenic) and the rRNA fraction | A no-UV control should have far fewer reads overall. A high rRNA fraction is common in iCLIP and not an error in itself. |
| `gene_counts.csv` | Crosslink events per gene (deduplicated reads, sense strand) | Input for your own comparisons. |
| `sample_pca_heatmap.pdf` | Sample correlation heatmap and PCA from `gene_counts.csv` | Replicates of a condition should group together. |

Numbers to check in MultiQC:

* **Reads kept by the barcode quality filter**: usually most reads. A large loss means low quality in the
  first 15 nt.
* **Uniquely mapped reads (STAR)**: often 40–80 % for human iCLIP. Much lower values point to adapter dimers,
  rRNA or the wrong genome.
* **Duplicate rate (UMI-tools)**: iCLIP libraries often have high PCR duplication (50–90 % is not unusual).
  What matters is the number of reads left after deduplication: a few million unique crosslink events per
  condition is a comfortable amount for PureCLIP.

## `bam/`

* `<sample>.duprm.bam` (+ `.bai`): uniquely mapped reads after PCR duplicate removal. The UMI is at the
  end of each read name.
* `<sample>.duprm.log`: UMI-tools log (also in MultiQC).
* `merged_<group>.bam`: replicates of a PureCLIP group merged (the input of PureCLIP).

## `bigwig/`

`<sample>.plus.bw` and `.minus.bw`: the number of crosslink events per nucleotide, one file per strand. A
crosslink event is the nucleotide just upstream of the read start (paper 4.2). `merged_<group>.*.bw` are
the same for the merged replicates. Open them in IGV together with the PureCLIP sites. Values are raw
counts (not normalised to library size).

## `peaks/` – PureCLIP

PureCLIP runs once per condition with at least one sample marked `Y` in "Used for peak calling", and once
on all marked UV samples together (`all_UV`) when they come from more than one condition. Check
`python samplesheet.py <sheet>` to see the groups.

* `PureCLIP.<group>.crosslink_sites.bed`: single-nucleotide crosslink sites. Columns: chromosome, start,
  end, state, score, strand. The score is PureCLIP's log posterior probability ratio; higher is more
  confident.
* `PureCLIP.<group>.crosslink_regions.bed`: neighbouring sites merged into regions, with the summed score.

## `pipeline_info/`

The pipeline version, the config file and sample sheet the run used, and the package versions of each
conda environment. Keep this folder with your results: it is what a reviewer asks for.

## Next steps: binding sites in R

The paper's last steps (binding-site definition, replicate reproducibility and annotation, sections 5.2–6)
are done with the Bioconductor package [BindingSiteFinder](https://bioconductor.org/packages/BindingSiteFinder/).
Its inputs are the PureCLIP crosslink sites and the per-replicate bigWig files from this pipeline. A minimal
start (see the BindingSiteFinder vignette for the full workflow and the choice of binding-site width):

```r
library(BindingSiteFinder)
library(rtracklayer)

sites <- import("output/peaks/PureCLIP.WT_UV.crosslink_sites.bed", format = "BED")
meta <- data.frame(
  id        = c(1, 2),
  condition = factor(c("WT", "WT")),
  clPlus    = c("output/bigwig/WT_UV_1.plus.bw",  "output/bigwig/WT_UV_2.plus.bw"),
  clMinus   = c("output/bigwig/WT_UV_1.minus.bw", "output/bigwig/WT_UV_2.minus.bw"))
bds <- BSFDataSetFromBigWig(ranges = sites, meta = meta)
# continue with BSFind() or the step-by-step functions in the vignette
```

## Cleaning up

`tmp/` holds the filtered, demultiplexed and mapped reads. When you are happy with the results you can
delete it to save space, but gwf then sees the intermediate files as missing and wants to rerun everything
on the next `gwf run`. So delete `tmp/` only when the analysis is finished, or keep a copy.
