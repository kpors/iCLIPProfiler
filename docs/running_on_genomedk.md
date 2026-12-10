# Running iCLIPProfiler on GenomeDK (or another Slurm cluster)

Two runs, in this order:

1. **Small test** (about 15 minutes, mostly queue time): checks the installation and the cluster set-up.
2. **Full run** on your own data.

Replace `<project>` with your GenomeDK project (the Slurm account, e.g. `iclippors`) and `<user>` with
your user name.

## 0. One-time set-up

```bash
ssh <user>@login.genome.au.dk
```

**Conda.** If you don't have conda/mamba on GenomeDK yet, install Miniforge in your home folder:

```bash
wget https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh
bash Miniforge3-Linux-x86_64.sh -b -p ~/miniforge3
~/miniforge3/bin/conda init bash && source ~/.bashrc
conda config --set channel_priority strict
```

**Get the pipeline** into your project folder (code and data can live in different folders):

```bash
cd /faststorage/project/<project>
git clone https://github.com/kpors/iCLIPProfiler.git
# before the GitHub repository exists: copy the folder from your computer instead, e.g.
#   rsync -av iCLIPProfiler_v1.1/ <user>@login.genome.au.dk:/faststorage/project/<project>/iCLIPProfiler/
cd iCLIPProfiler
```

**Environments** (10–20 minutes, run them on the login node):

```bash
mamba env create -f environment.yml          # iclipprofiler
mamba env create -f envs/pureclip.yml        # iclipprofiler_pureclip
mamba env create -f envs/deseq2.yml          # iclipprofiler_deseq2
conda activate iclipprofiler
gwf config set backend slurm
```

## 1. Small test

```bash
conda activate iclipprofiler
cd /faststorage/project/<project>/iCLIPProfiler
export ICLIP_CONFIG=test/config.test.yaml
```

Open `test/config.test.yaml` and set `account: <project>`. Then:

```bash
python samplesheet.py test/Sample_info_test.txt test/data_small/reads   # 2 samples, 1 PureCLIP run
gwf status        # 37 targets, all "shouldrun"
gwf run
watch -n 30 gwf status      # Ctrl-C to leave; or just run 'gwf status' now and then
```

The jobs are small (at most 4 cores and 4 GB), so they usually start at once. When every target shows
`completed`:

```bash
bash test/check_outputs.sh      # should end with "All checks passed."
```

Then look at `test/data/output/quality_reports/multiqc_report.html` (copy it to your computer or open it
in the GenomeDK desktop) and see [test/README.md](../test/README.md) for what to check.

### If something fails

| What you see | What it means | What to do |
|---|---|---|
| a target shows `failed` | the job stopped with an error | `gwf logs -e <target>` shows the error. Fix, then `gwf run` again: only the failed target and what follows are rerun |
| `multiqc` fails with `No module named 'pkg_resources'` | the environment was made from an `environment.yml` before v1.1 pinned `setuptools<81` | `conda activate iclipprofiler && mamba install 'setuptools<81'`, then `gwf run` |
| a `demultiplex_*` job keeps running far longer than the others | Flexbar's online update check hangs on a node without internet access | `gwf cancel demultiplex_*`, add `--version-check OFF` to `flexbar_extra` in the config (the default since v1.1, so only configs copied from older versions lack it), then `gwf run` |
| `pca_heatmap` fails in `rlog` / `locfit` ("out of vertex space") | too few counts for DESeq2's transformation (can happen on test data) | not a problem for the pipeline results; the other outputs are complete |
| jobs stay `submitted` for a long time | waiting in the Slurm queue | `squeue -u $USER`; lower the `resources:` in the config if they ask for more than needed |
| Slurm rejects jobs ("Invalid account") | `account:` is empty or wrong | set `account: <project>` in the config |

## 2. Full run on your own data

### Folders

Make one run folder per data set. `new_run.py` sets it up:

```bash
python /faststorage/project/<project>/iCLIPProfiler/new_run.py /faststorage/project/<project>/iclip_runs/my_iclip_run
cd /faststorage/project/<project>/iclip_runs/my_iclip_run
cp /faststorage/project/<project>/iCLIPProfiler/input/Sample_info_iCLIP.example.txt Sample_info_iCLIP.txt   # then fill it in
ln -s /path/to/your/raw/fastq/*.fq.gz files/        # links are fine, no need to copy
```

```
my_iclip_run/
├── workflow.py                 3-line stub that loads the pipeline with this folder's config.yaml
├── config.yaml                 copy of iCLIPProfiler/config.yaml, to edit
├── Sample_info_iCLIP.txt       your sample sheet
└── files/                      your raw FASTQ files (or links to them)
```

Everything the run makes (`reference/`, `tmp/`, `output/`, and gwf's own state and logs in `.gwf/`)
ends up in this folder. So the pipeline folder stays clean, and several runs never get in each other's
way. Run every gwf command **from inside the run folder**.

### Config

Edit `config.yaml`:

```yaml
account: <project>
sample_sheet: Sample_info_iCLIP.txt
fastq_dir: files
```

**Reference.** Either download it into `reference/downloads/` (see the main README, ~1 GB, then STAR
builds its index in the first job, ~1 hour, 64 GB), or point to reference files you already have:

```yaml
genome_fasta: /faststorage/project/<project>/reference/GRCh38.p13.genome.fa.gz
annotation_gtf: /faststorage/project/<project>/reference/gencode.v42.chr_patch_hapl_scaff.annotation.gtf.gz
refflat: /faststorage/project/<project>/reference/refFlat.txt.gz
star_index: ""      # or the folder of an existing index built with sjdbOverhang 134
```

`sjdbOverhang` = read length − UMI+barcode length − 1. For 150 nt reads and `NNNNNxxxxxxNNNN` barcodes this
is 150 − 15 − 1 = **134**. Only reuse an index that was built with this value and the same genome and GTF.

### Check, then run

```bash
cd /faststorage/project/<project>/iclip_runs/my_iclip_run
conda activate iclipprofiler
python /faststorage/project/<project>/iCLIPProfiler/samplesheet.py Sample_info_iCLIP.txt files
gwf config set backend slurm      # once per run folder
gwf status
gwf run
```

Read the output of the sheet check before you run: it lists every sample, its condition and the PureCLIP
runs. Only conditions with samples marked `Y` in "Used for peak calling" get a PureCLIP run.

### Time and resources (human genome, defaults)

| Step | Per job | Typical time |
|---|---|---|
| STAR index (once) | 8 cores, 64 GB | ~1 h |
| quality filter, demultiplexing | 1–4 cores, 8–16 GB | 0.5–3 h per FASTQ |
| STAR mapping | 8 cores, 64 GB | 0.5–2 h per sample |
| dedup, bigWigs, metrics, counts | 1 core, 8–16 GB | < 1 h per sample |
| PureCLIP | 25 cores, 128 GB | 2–24 h per group |

These are rough. If jobs are killed for memory or time (`gwf logs -e <target>` mentions `OUT_OF_MEMORY` or
`TIMEOUT`), raise that step in `resources:` and `gwf run` again (from the run folder).

### Afterwards

* QC first: `output/quality_reports/multiqc_report.html`, the barcode plots and the PCA
  (see [output.md](output.md) for what good values look like).
* Keep `output/pipeline_info/` with the results.
* `tmp/` can be deleted when the analysis is finished (see [output.md](output.md#cleaning-up)).
