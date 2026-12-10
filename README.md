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

and adds a few extra QC steps. It runs on a Slurm cluster or locally.

## Quick start

```bash
git clone https://github.com/kpors/iCLIPProfiler.git && cd iCLIPProfiler
mamba env create -f environment.yml && mamba env create -f envs/pureclip.yml && mamba env create -f envs/deseq2.yml
conda activate iclipprofiler
bash test/run_test.sh                        # small test, no downloads, a few minutes
```

Then follow the [step-by-step guide](#step-by-step) for your own data.

## Requirements

* **conda/mamba** (tested with mamba 1.5). The environments pin every tool version, including **gwf 2.1.1**.
* **Linux** for real data, on a Slurm cluster or a large workstation. A laptop can run the test, not a
  human data set.
* **Compute for a human data set:** the STAR index needs about 32 GB of memory (the job asks for 64 GB),
  STAR alignment 32–64 GB per sample, the read quality filter 64 GB, and PureCLIP up to 128 GB, 25 cores and
  24 hours per group. Plan for about 30 GB for the reference and index plus 2–3 times the size of your
  FASTQ files for `tmp/` and `output/`. Every memory and time request can be changed in `config.yaml`
  (`resources:`).
* **Mac** (test only): create the environments with `CONDA_SUBDIR=osx-64` in front of each `mamba env
  create` command (Apple Silicon runs them through Rosetta).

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

## Step by step

All commands are run in a terminal. `/path/to/iCLIPProfiler` is the folder you cloned, and
`/path/to/my_run` is a new folder for one data set.

### 1. Install (once)

```bash
git clone https://github.com/kpors/iCLIPProfiler.git
cd iCLIPProfiler
conda config --set channel_priority strict
mamba env create -f environment.yml          # 'iclipprofiler'
mamba env create -f envs/pureclip.yml        # 'iclipprofiler_pureclip'
mamba env create -f envs/deseq2.yml          # 'iclipprofiler_deseq2'
```

### 2. Run the test (recommended)

```bash
cd /path/to/iCLIPProfiler
conda activate iclipprofiler
bash test/run_test.sh                        # ends with "All checks passed."
```

See [test/README.md](test/README.md) for running the test through Slurm instead.

### 3. Download the reference (once, shared by all runs)

```bash
mkdir -p /path/to/iCLIPProfiler/reference/downloads
cd /path/to/iCLIPProfiler/reference/downloads
wget https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_42/GRCh38.p13.genome.fa.gz
wget https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_42/gencode.v42.chr_patch_hapl_scaff.annotation.gtf.gz
wget https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/refFlat.txt.gz
```

The STAR index is built from these by the first run (about 1 hour) and reused by later runs. See
[Reference options](#reference-options) for other genomes or an existing index.

### 4. Make a run folder

```bash
python /path/to/iCLIPProfiler/new_run.py /path/to/my_run
cd /path/to/my_run
```

This makes `config.yaml` (settings), `files/` (for the FASTQ files) and a small `workflow.py` that loads
the pipeline. All results, and gwf's own state and logs, stay in this folder, so runs never mix.

### 5. Add your FASTQ files

```bash
cd /path/to/my_run
ln -s /path/to/raw/fastq/*.fq.gz files/      # links are fine; copying works too
```

Raw single-end FASTQ files (`.fq.gz`, `.fastq.gz` or uncompressed). iCLIP uses read 1 only: it starts with
UMI1 + experimental barcode + UMI2, followed by the cDNA. A file can hold one sample or several
multiplexed samples.

### 6. Fill in the sample sheet

```bash
cd /path/to/my_run
cp /path/to/iCLIPProfiler/input/Sample_info_iCLIP.example.txt Sample_info_iCLIP.txt
```

Edit `Sample_info_iCLIP.txt` in Excel (save as "Tab delimited text") or a text editor. See
[Sample sheet](#sample-sheet) for the columns.

### 7. Edit the settings

Open `config.yaml` in the run folder and set at least:

```yaml
account: my_slurm_account            # leave "" if your cluster has no accounts
sample_sheet: Sample_info_iCLIP.txt
fastq_dir: files
```

See [Configuration](#configuration) for the other settings.

### 8. Check the sample sheet

```bash
cd /path/to/my_run
conda activate iclipprofiler
python /path/to/iCLIPProfiler/samplesheet.py Sample_info_iCLIP.txt files
```

This prints every sample, its condition and the PureCLIP runs, and ends with "FASTQ files: all found".
Fix any error it reports before you go on.

### 9. Run

```bash
cd /path/to/my_run
conda activate iclipprofiler
gwf config set backend slurm                 # once per run folder (on a cluster)
gwf status                                   # what will run
gwf run                                      # submit the jobs
```

Without a cluster, run locally instead (two terminals, both in the run folder):

```bash
gwf -b local workers -n 8                    # terminal 1: keep it running
gwf -b local run                             # terminal 2
```

### 10. Follow the run and fix problems

```bash
gwf status                                   # completed / running / failed for every job
gwf status | grep failed                     # only the failed jobs
gwf logs -e <target>                         # error output of one job, e.g. gwf logs -e star_WT_UV_1
gwf info <target>                            # its inputs, outputs and command
gwf cancel                                   # stop all running jobs
gwf clean <target>                           # delete a job's outputs so it runs again
gwf run                                      # resubmit; only what is missing or failed runs
```

If a job was killed for memory or time (`OUT_OF_MEMORY` or `TIMEOUT` in its log), raise that step under
`resources:` in `config.yaml`, then `gwf clean <target>` and `gwf run`.

### 11. Look at the results

```bash
cd /path/to/my_run/output
ls peaks/                                    # PureCLIP crosslink sites and regions
open quality_reports/multiqc_report.html     # Mac; on a cluster copy it to your computer first
```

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
in R with BindingSiteFinder. When the analysis is finished you can delete `tmp/` (but then gwf wants to
rerun everything, so keep it while you might rerun steps).

## Sample sheet

The sheet is tab-separated. Above the table, the pipeline reads the line `Maximum read length (bp)`: the
**sequencing read length** (e.g. 150), not the insert length. It sets STAR's `sjdbOverhang`; if you change
it, the STAR index is rebuilt. The other lines are for your own records. The table starts at the header
line that begins with `File name`, one row per sample:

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

## Configuration

All settings are in `config.yaml`, with comments: your cluster account, paths, the parameters of each step,
and the memory and walltime of each step (`resources:`). Relative paths are relative to the folder of the
config file. Settings you leave out get their default value; a misspelled setting gives a warning.

The defaults follow the paper, with three exceptions that the original analysis used:

* `min_read_length: 18` (the paper uses 15)
* `flexbar_extra: "-q TAIL -qf i1.8 -qt 30 --version-check OFF"` adds 3′ quality trimming (not in the
  paper; remove `-q TAIL -qf i1.8 -qt 30` to follow the paper exactly). `--version-check OFF` only stops
  Flexbar's online update check, which hangs on cluster nodes without internet
* PureCLIP runs without `-ld` (higher numeric precision), which the paper uses. Add it with
  `pureclip_extra: "-ld"` if PureCLIP has numeric problems on very deep data. It needs more memory and time.

To change a memory or time request, e.g. for STAR:

```yaml
resources:
  star_align: {memory: 96g, walltime: "08:00:00"}
```

## Reference options

* **Existing reference files:** set full paths in `config.yaml`. Files ending in `.gz` are unpacked into
  `reference_dir`, others are used as they are:

  ```yaml
  genome_fasta: /data/shared/reference/GRCh38.p13.genome.fa.gz
  annotation_gtf: /data/shared/reference/gencode.v42.chr_patch_hapl_scaff.annotation.gtf.gz
  refflat: /data/shared/reference/refFlat.txt.gz
  ```

* **Existing STAR index:** set `star_index: /path/to/star_index`. It must be built from the same genome and
  GTF with `--sjdbOverhang` = read length − UMI+barcode length − 1 (134 for 150 nt reads and
  `NNNNNxxxxxxNNNN` barcodes; step 8 prints the trimmed read length).
* **Different read lengths:** the shared index fits one read length. For a data set with another read
  length, give that run its own reference with `reference_dir: reference` in its `config.yaml`.
* **Other organisms:** any genome works if the GTF has `gene_type` (GENCODE) or `gene_biotype` (Ensembl)
  attributes and the refFlat file uses the same chromosome names (UCSC `chr1` vs. Ensembl `1`). For mouse:
  GENCODE mouse releases (`Gencode_mouse/release_M..`) with UCSC `mm39/database/refFlat.txt.gz`.

## How gwf decides what to run

* The workflow is a set of **targets** (jobs) with input and output files. A target runs when an output is
  missing or older than an input. **Adding a sample** therefore only runs the new sample's jobs (and the
  summaries that include it).
* **Changing a setting** in `config.yaml` (e.g. `min_read_length`) is not always noticed. To redo a step,
  run `gwf clean <target>` (add `--all` for final targets such as `pureclip_*` or `multiqc`); every step
  after it is then redone too.
* `gwf status` already creates `tmp/lists/` with small helper files (adapters, barcodes, sample table).
* A detailed walk-through for Slurm clusters, with typical run times: [docs/running_on_a_cluster.md](docs/running_on_a_cluster.md).

## Testing

```bash
bash test/run_test.sh
```

runs the whole workflow on a small data set that is part of the repository (`test/data_small/`: reads from
a UV sample and a no-UV control, and a 10 Mb slice of human chr21) and then checks the outputs with
`test/check_outputs.sh`. It needs no downloads. See [test/README.md](test/README.md), also for building a
test set from your own data.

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
