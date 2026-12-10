# Changes from the original 2022-23 version

The pipeline steps and tool parameters are the same as before, apart from the points marked **(behaviour)**.

## Bugs fixed
- `workflow.py` wrote `tmp/lists/*` at import time before the folder existed, which crashed a clean checkout. Folders are now created first, and helper files are only rewritten when their content changes (so gwf does not rerun everything).
- Flexbar's barcode file was never created. It is now written per FASTQ from the sample sheet.
- `pca_heat.R` read the wrong command-line arguments, matched samples to non-existent `S1..Sn` columns, never saved plots, and its target had no outputs (so it reran every time). It now writes `sample_pca_heatmap.pdf`.
- `merge_count_list.py`: the header had a leading space per sample, htseq `__` summary rows were included, and the column order could differ from the header.
- Fixed the STAR input file name (`..._rmw.fastqq`), the `star_qc` paths for `.fq` files, the missing PureCLIP regions output, and a barcode-length check that only printed a message.
- `htseq-count`, `bedSort` and `bedGraphToBigWig` were used but missing from `environment.yml`.

## Generalised
- Settings moved to `config.yaml` (account, paths, Flexbar/UMI-tools/PureCLIP options).
- The sample sheet is read by column names instead of fixed line numbers (`samplesheet.py`), with checks for missing FASTQs, duplicate names and barcode layout.
- UMI/barcode lengths (previously hard-coded 15 and 5/6) and the expected barcodes come from the sample sheet.
- Peak-calling groups (previously hard-coded `LED60, LS15, LS60, noUV`) come from the sample names; `all_UV` merges every UV-treated sample.
- Templates take explicit paths; all file naming is in `workflow.py`.

## Behaviour changes
- **(behaviour)** `fastx_trimmer`/`fastq_quality_filter` get `-Q 33` (Illumina 1.8+ quality encoding). Configurable via `phred_offset`.
- **(behaviour)** Raw FASTQs are no longer unzipped to disk; all tools read `.gz` directly, and Flexbar writes gzipped output.
- **(behaviour)** `barcode_qc.py` streams the file (it used to load everything into 128 GB of RAM), plots 2 × n barcodes as in the paper, colours the expected barcodes and writes all counts to a TSV.
- **(behaviour)** `rm_whitespace.py` only edits header lines (every 4th line).
- **(behaviour)** STAR `--quantMode GeneCounts` was dropped (its output was not used; gene counts come from htseq-count on deduplicated reads).
- **(behaviour)** `mk_ribo_intervals.py` selects genes by `gene_type` rRNA/Mt_rRNA instead of the text "rRNA" anywhere in the line.
- **(behaviour)** htseq-count is run with explicit `-s yes -t exon -i gene_id` (the same as its defaults).
- The STAR index is built in `reference/star_index/` instead of the download folder.
