# Test run

## The built-in test (no downloads)

`test/data_small/` holds a tiny real iCLIP data set:

* `reads/`: raw reads of a UV-crosslinked sample (`L8_LED60_1_L1_1.fq.gz`, barcode `TGGTCA`, ~23,500
  reads) and a no-UV control (`L8_noUV_L1_1.fq.gz`, barcode `GGACGG`, ~11,000 reads). About 80 % of them map to
  the reference slice below; the rest are random other reads from the same libraries.
* `reference/`: a 10 Mb slice of human chr21 (GRCh38 chr21:30,000,001–40,000,000) called `chr21_slice`,
  with the GENCODE v42 genes and UCSC refFlat transcripts that lie inside it. Coordinates are shifted:
  position *x* on `chr21_slice` is position *x* + 30,000,000 on chr21.

The numbers it produces mean nothing biologically. The test shows that every step runs and that the
outputs look sane.

### Locally (laptop or an interactive cluster node)

```bash
conda activate iclipprofiler
bash test/run_test.sh
```

This starts `gwf -b local workers`, runs the workflow with `test/config.test.yaml`, waits, and then runs
`test/check_outputs.sh`. It ends with "All checks passed." Set `CORES=8` in front to use more cores.

### On a Slurm cluster

```bash
conda activate iclipprofiler
gwf config set backend slurm
export ICLIP_CONFIG=test/config.test.yaml
# Slurm account: set 'account:' in test/config.test.yaml if your cluster needs one
gwf status
gwf run
gwf status            # repeat until everything is completed
bash test/check_outputs.sh
```

All jobs ask for at most 4 GB and 4 cores, so they start quickly.

### What to look at

* `test/data/output/quality_reports/multiqc_report.html` lists both samples.
* `test/data/output/quality_reports/barcodes/*_barcodefreq.png` shows the expected barcode on top.
* `test/data/output/bigwig/` has plus/minus bigWigs. Open them in IGV with
  `test/data_small/reference/chr21_slice.fa.gz` as the genome (unzipped copy in `test/data/reference/`).
* `test/data/output/peaks/PureCLIP.L8_LED60.crosslink_sites.bed` is not empty. Only `L8_LED60` gets a
  PureCLIP run, because the no-UV control is not marked for peak calling.

Delete `test/data/` to run the test again from scratch.

## A test set from your own data

`make_test_data.sh` subsamples your own FASTQ files and cuts one chromosome from your reference, for a
quick check of a new data set or organism. From the repository root:

```bash
bash test/make_test_data.sh \
     reference/downloads/GRCh38.p13.genome.fa.gz \
     reference/downloads/gencode.v42.chr_patch_hapl_scaff.annotation.gtf.gz \
     reference/downloads/refFlat.txt.gz \
     input/files/sampleA.fq.gz input/files/sampleB.fq.gz
cp test/Sample_info_test.txt test/Sample_info_own_data.txt      # then edit it for your files
ICLIP_CONFIG=test/config.own_data.yaml gwf status
```

Set `CHROM=chr1` or `NREADS=200000` in front of the command to change the chromosome or the number of
reads. Everything is written to `test/data/`. Most reads come from other chromosomes, so the mapping rate
is low (a few percent).
