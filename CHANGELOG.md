# Changelog

All notable changes to iCLIPProfiler. The format follows [Keep a Changelog](https://keepachangelog.com/),
and versions follow [Semantic Versioning](https://semver.org/).

## [1.1.0] – 2026-12

Changes after a first-time-user review. The analysis itself (tools and parameters) is unchanged, apart
from the points marked **(behaviour)**.

### Added
- A small test data set in `test/data_small/` (reads from one UV and one no-UV sample, renamed to neutral
  names, and a chr21 slice), so the test runs from a fresh
  clone without downloads: `bash test/run_test.sh`. `test/check_outputs.sh` checks the outputs.
- Optional `Condition` column in the sample sheet.
- `new_run.py`: sets up a run folder with its own config and a small `workflow.py`. gwf then keeps each
  run's state and logs in the run folder, so several runs from one copy of the pipeline do not mix.
  Jobs run in the config file's folder. The run's config points to the pipeline folder's `reference/`, so the reference
  is downloaded and indexed once for all runs.
- `resources:` in `config.yaml`: memory and walltime per step, no code edits needed for another cluster.
- `star_index:` setting to reuse an existing STAR index, and full paths for the reference files.
- `output/pipeline_info/`: pipeline version, the config and sample sheet used, and software versions.
- `python samplesheet.py <sheet> [<fastq folder>]` now also prints the PureCLIP groups and checks the FASTQ
  files; documented in the README as step 0.
- `docs/output.md`: what each output file is, what good QC values look like, next steps in R.
- Unit tests for the sample sheet parser (`tests/`, pytest) and GitHub Actions CI.
- README: quick start, requirements, "gwf in one minute", shared references and other organisms.

### Changed
- **(behaviour)** "Used for peak calling" is now used: PureCLIP runs only on conditions with samples marked
  `Y` (and `all_UV` on the marked UV samples). If no sample is marked, every condition is used as before.
  `all_UV` is skipped when it would be the same as a single condition.
- **(behaviour)** Every job runs in bash and stops at the first failing command (`bash -eo pipefail`).
  Before, jobs failed on systems where `/bin/sh` is not bash (Debian/Ubuntu), and a failing command in the
  middle of a job could go unnoticed.
- Paths in `config.yaml` are relative to the config file's folder (they were relative to the current
  folder), and the helper scripts are found from the workflow's folder. `gwf -f /path/to/workflow.py`
  now works from anywhere.
- Settings left out of `config.yaml` get defaults; misspelled settings give a warning; `star_threads` is
  used for both the STAR index and alignment (the defaults differed: 16 and 8).
- `account:` is empty by default (it was the author's own cluster account).
- Conda environments renamed to `iclipprofiler`, `iclipprofiler_pureclip` and `iclipprofiler_deseq2`, with
  every version pinned. gwf 2.1.1 from the `gwforg` channel.
- The real sample sheet is no longer tracked by git; copy the example sheet instead.

### Fixed
- The sample sheet parser silently stopped at a row with a mistyped file extension, read any unknown
  `Treatment` value as "control", and did not check for empty names, barcodes or adapters or for names that
  give the same job name. All of these now stop with a message that names the line.
- The read quality filter ran out of memory on full-size FASTQ files (seqtk keeps every read ID in
  memory): it now asks for 64 GB and 12 h, and writes its outputs under a temporary name first, so a
  killed job leaves no half-written file behind.
- Unpacking a reference file failed when its folder did not exist yet (e.g. with full reference paths).
- Flexbar's online update check is off by default (`--version-check OFF` in `flexbar_extra`): it hung
  demultiplexing jobs on cluster nodes without internet access.
- MultiQC 1.11 failed to start in a fresh environment ("No module named 'pkg_resources'"):
  `environment.yml` now pins `setuptools<81`.
- Uncompressed FASTQ files were accepted by the sheet but failed in the quality filter.

## [1.0.0] – 2026-12-09

First public version: the 2022-23 lab pipeline cleaned up for GitHub. See
[docs/CHANGES_from_original.md](docs/CHANGES_from_original.md) for the changes from the lab version.
