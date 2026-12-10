<p align="center">
  <img src="docs/logo.svg" alt="iCLIPProfiler" width="560">
</p>

<p align="center">
  <a href="https://github.com/kpors/iCLIPProfiler/actions/workflows/ci.yml"><img src="https://github.com/kpors/iCLIPProfiler/actions/workflows/ci.yml/badge.svg" alt="CI"></a>
  <img src="https://img.shields.io/badge/workflow-gwf-1A9BA6" alt="gwf">
  <img src="https://img.shields.io/badge/license-MIT-F28C28" alt="MIT">
</p>

# iCLIPProfiler

A [gwf](https://gwf.app) workflow that takes iCLIP sequencing reads to RBP crosslink sites. It
implements the pipeline described in

> Busch A, Brüggemann M, Ebersberger S, Zarnack K. **iCLIP data analysis: A complete pipeline from
> sequencing reads to RBP binding sites.** *Methods* 178:49–62 (2020).
> [doi:10.1016/j.ymeth.2019.11.008](https://doi.org/10.1016/j.ymeth.2019.11.008)

and adds a few extra QC steps. It runs on a Slurm cluster (developed on GenomeDK) or locally.

## Quick start

```bash
git clone https://github.com/kpors/iCLIPProfiler.git && cd iCLIPProfiler
conda config --set channel_priority strict
mamba env create -f environment.yml          # 'iclipprofiler'
mamba env create -f envs/pureclip.yml        # 'iclipprofiler_pureclip'
mamba env create -f envs/deseq2.yml          # 'iclipprofiler_deseq2'
conda activate iclipprofiler

bash test/run_test.sh                        # small test, no downloads, a few minutes

# your own data:
cp input/Sample_info_iCLIP.example.txt input/Sample_info_iCLIP.txt   # then fill it in
python samplesheet.py input/Sample_info_iCLIP.txt input/files         # check it
gwf config set backend slurm                 # once, on the cluster
gwf status && gwf run
```

## Requirements

* **conda/mamba** (tested with mamba 1.5) and the three environments above. They pin every tool version,
  including **gwf 2.1.1**.
* **Linux** for real data. On a **Mac**, create the environments with `CONDA_SUBDIR=osx-64` in front of
  each command, then run `conda config --env --set subdir osx-64` inside each activated environment so
  later installs stay on the same platform (Apple Silicon runs them through Rosetta).
* **Compute for a human data set:** the STAR index needs about 32 GB of memory (the job asks for 64 GB),
  STAR alignment 32–64 GB per sample, and PureCLIP up to 128 GB, 25 cores and 24 hours per group. Plan for
  about 30 GB for the reference and index plus 2–3 times the size of your FASTQ files for `tmp/` and
  `output/`. A laptop can run the test, not a human data set.
* Every memory and time request can be changed in `config.yaml` (`resources:`).

## What it does

| Step | Tool | Paper section |
|---|---|---|
| Quality report of raw reads | FastQC | 3.2.1 |
| Keep reads whose UMI+barcode region has Phred ≥ 10 at every position | fastx_trimmer, fastq_quality_filter, seqtk | 3.2.2 |
| Barcode frequency plot (expected vs. unexpected barcodes) | `scripts/barcode_qc.py` | 3.2.3 |
| Demultiplexing, barcode/UMI removal (UMI moved to read ID), adapter trimming | Flexbar | 3.3 |
| Mapping: no 5′ soft-clipping, ≤ 4 % mismatches, unique reads only | STAR | 3.4 |
| PCR duplicate removal by UMI | UMI-tools | 4.1 |
| Crosslink events (nucleotide upstream of read start) as strand-specific bigWigs | bedtools, bedGraphToBigWig | 4.2 |
| Crosslink sites and regions on merged replicates | PureCLIP | 5.1 |
| *Extra:* RNA-seq metrics (gene body, rRNA fraction) before and after deduplication | gatk CollectRnaSeqMetrics | – |
| *Extra:* crosslinks per gene, sample correlation heatmap and PCA | htseq-count, DESeq2, pheatmap | – |
| *Extra:* one combined QC report | MultiQC | – |

The paper's last steps (binding-site definition, replicate reproducibility filter and annotation,
sections 5.2–6) are not included. Run them on the PureCLIP output and bigWig files with the R/Bioconductor
package [BindingSiteFinder](https://bioconductor.org/packages/BindingSiteFinder/) from the same group
(see [docs/output.md](docs/output.md#next-steps-binding-sites-in-r)).

## Input

### 1. Sequencing reads

Put the raw single-end FASTQ files (`.fq.gz` or `.fastq.gz`; uncompressed files work too) in
`input/files/`. iCLIP uses read 1 only. Read 1 starts with UMI1 + experimental barcode + UMI2, followed by
the cDNA (the crosslink site is the nucleotide just upstream of it). A FASTQ file can contain one sample or
several multiplexed samples.

### 2. Sample sheet

Copy `input/Sample_info_iCLIP.example.txt` to `input/Sample_info_iCLIP.txt` and fill it in. It is a
tab-separated sheet, so you can edit it in Excel and save it as "Tab delimited text". The pipeline reads:

* the line `Maximum read length (bp)`: the **sequencing read length** (e.g. 150), not the insert length.
  It sets STAR's `sjdbOverhang`; if you change it, the STAR index is rebuilt. The `Organism` line and the
  other lines above the table are for your own records.
* the table below the header line that starts with `File name`, one row per sample:

| Column | Meaning |
|---|---|
| File name | Raw FASTQ file in `input/files/` |
| Sample name | Name of the sample after demultiplexing (letters, digits, `_` and `-`) |
| Genotype | Used as annotation in the QC plots |
| UMI+Barcode+UMI | e.g. `NNNNNTGGTCANNNN` (N = UMI positions). All samples must have the same layout |
| Adapter | 3′ adapter sequence, e.g. `AGATCGGAAGAGCGGTTCAG` |
| Treatment | `Yes` for UV-crosslinked samples, `No` for controls |
| Used for peak calling | `Y` for samples that PureCLIP should use. If no sample is marked, every condition is used |
| Condition *(optional)* | Replicates with the same condition are merged for PureCLIP. Without this column the condition is the sample name without its trailing `_<number>`, e.g. `WT_UV_1` and `WT_UV_2` → `WT_UV` |

The table ends at the first row with an empty file name. The workflow stops with a clear message if a row
has an unknown value (e.g. `Treatment: UV+`), an empty sample name, barcode or adapter, a file name that is
not a FASTQ file, or if a listed FASTQ file is missing.

**Step 0: check your sheet.** This prints the samples, conditions and PureCLIP runs the workflow will make:

```bash
python samplesheet.py input/Sample_info_iCLIP.txt input/files
```

### 3. Reference files

Download into `reference/downloads/` (file names as in `config.yaml`):

```bash
mkdir -p reference/downloads && cd reference/downloads
wget https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_42/GRCh38.p13.genome.fa.gz
wget https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_42/gencode.v42.chr_patch_hapl_scaff.annotation.gtf.gz
wget https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/refFlat.txt.gz
cd ../..
```

**Shared references.** `genome_fasta`, `annotation_gtf` and `refflat` can also be full paths, e.g. to a
lab-wide reference folder. Files ending in `.gz` are unpacked into `reference/`, others are used as they
are. Set `star_index:` to reuse an existing STAR index; it must be built from the same genome and GTF with
`--sjdbOverhang` = read length − UMI+barcode length − 1 (the check command above prints the trimmed length).

**Other organisms.** Any genome works if:
* the GTF has `gene_type` (GENCODE) or `gene_biotype` (Ensembl) attributes, which the rRNA metrics use;
* the refFlat file is for the same assembly and uses the same chromosome names (UCSC uses `chr1`, Ensembl
  uses `1`; convert one of them if they differ).

For mouse: GENCODE mouse releases (`Gencode_mouse/release_M..`) with UCSC `mm39/database/refFlat.txt.gz`.

## Configuration

All settings are in `config.yaml`, with comments: your cluster account, paths, the parameters of each step,
and the memory and walltime of each step (`resources:`). Relative paths are relative to the folder of the
config file, so code and data can live in different places. Settings you leave out get their default
value; a misspelled setting gives a warning.

**One folder per run.** `python new_run.py <run folder>` makes a run folder with its own `config.yaml`,
a `files/` folder for the FASTQs and a small `workflow.py` that loads the pipeline. Run gwf from that
folder: all results, and gwf's own state and logs, stay in it, so several data sets can be analysed with
one copy of the pipeline. The reference stays shared in the pipeline folder's `reference/`, so it is
downloaded and indexed only once. See [docs/running_on_genomedk.md](docs/running_on_genomedk.md).

To use another config file with the repository's own `workflow.py`, set `ICLIP_CONFIG=path/to/config.yaml`.

The defaults follow the paper, with three exceptions that the original analysis used:

* `min_read_length: 18` (the paper uses 15)
* `flexbar_extra: "-q TAIL -qf i1.8 -qt 30 --version-check OFF"` adds 3′ quality trimming (not in the
  paper; remove `-q TAIL -qf i1.8 -qt 30` to follow the paper exactly). `--version-check OFF` only stops
  Flexbar's online update check, which hangs on cluster nodes without internet
* PureCLIP runs without `-ld` (higher numeric precision), which the paper uses. Add it with
  `pureclip_extra: "-ld"` if PureCLIP has numeric problems on very deep data. It needs more memory and time.

## Running

```bash
conda activate iclipprofiler
gwf config set backend slurm      # once, on the cluster
gwf status                        # what will run
gwf run
```

### gwf in one minute

* The workflow is a set of **targets** (jobs) with input and output files. `gwf status` lists them,
  `gwf run` submits the ones that need to run, `gwf cancel` stops them.
* `gwf logs -e <target>` shows a job's error output (logs are kept in `.gwf/logs/`). `gwf info <target>`
  shows its inputs, outputs and command.
* A target runs when an output is missing or older than an input. **Adding a sample** therefore only runs
  the new sample's jobs (and the summaries that include it).
* **Changing a setting** in `config.yaml` (e.g. `min_read_length`) is not always noticed. To redo a step,
  delete its outputs with `gwf clean <target>` (add `--all` for final targets such as `pureclip_*` or
  `multiqc`); every step after it is then redone too.
* **Running locally:** start `gwf -b local workers -n <cores>` in a second terminal (same folder and
  environment), then use `gwf -b local run`. `test/run_test.sh` does this for you.
* `gwf status` already creates `tmp/lists/` with small helper files (adapters, barcodes, sample table).

## Output

```
output/
├── bam/                 <sample>.duprm.bam(.bai), dedup logs, merged_<group>.bam
├── bigwig/              <sample>.plus.bw / .minus.bw: crosslink events per nucleotide (also merged groups)
├── peaks/               PureCLIP.<group>.crosslink_sites.bed / .crosslink_regions.bed
├── pipeline_info/       version, config and sample sheet used, software versions
└── quality_reports/
    ├── multiqc_report.html
    ├── fastqc/          raw and trimmed reads
    ├── barcodes/        <fastq>_barcodefreq.png / .tsv
    ├── rnaseq_metrics/  Picard metrics before (raw) and after (duprm) deduplication
    ├── gene_counts.csv
    └── sample_pca_heatmap.pdf
```

[docs/output.md](docs/output.md) explains every file, what good QC values look like, and how to continue
in R with BindingSiteFinder. Intermediate files are in `tmp/`; see the note there before you delete it.

## Testing

`bash test/run_test.sh` runs the whole workflow on a small data set that is part of the repository
(`test/data_small/`: about 50,000 reads from a UV sample and a no-UV control, and a 10 Mb slice of human
chr21) and then checks the outputs with `test/check_outputs.sh`. It needs no downloads and runs on a laptop.
See [test/README.md](test/README.md), also for building a test set from your own data.

## Repository layout

```
workflow.py        gwf workflow: reads config + sample sheet, defines all targets
new_run.py         sets up a run folder (own config, results and gwf state)
templates.py       one gwf template per step
samplesheet.py     sample sheet parser and checks (also a command-line check)
config.yaml        settings
scripts/           helper scripts called by the templates
envs/              extra conda environments (PureCLIP, DESeq2)
input/             sample sheet; FASTQ files go in input/files/ (not tracked by git)
test/              test data, test configuration and scripts
tests/             unit tests for the sample sheet parser (pytest)
docs/              output documentation, logo
```

## Development

Every push and pull request is checked on GitHub ([CI](.github/workflows/ci.yml)): code style (ruff), unit
tests of the sample sheet parser (`python -m pytest tests`) and a check that the workflow builds. The full
test run is done weekly and on demand. See [CHANGELOG.md](CHANGELOG.md) for the version history.

## Citation

If you use this pipeline, please cite the Busch et al. (2020) paper above and this repository
(see `CITATION.cff`). Please also cite the tools: FastQC, FASTX-Toolkit, seqtk, Flexbar, STAR, SAMtools,
UMI-tools, BEDTools, UCSC kent utilities, PureCLIP, GATK/Picard, HTSeq, DESeq2 and MultiQC.

## License

MIT. See [LICENSE](LICENSE).
