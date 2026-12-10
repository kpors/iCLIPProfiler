#!/usr/bin/env bash
# Build a small test data set: a random subsample of each given FASTQ file and a
# one-chromosome reference. Run from the repository root inside the 'iclip'
# conda environment:
#
#   bash test/make_test_data.sh reference/downloads/GRCh38.p13.genome.fa.gz \
#        reference/downloads/gencode.v42.chr_patch_hapl_scaff.annotation.gtf.gz \
#        reference/downloads/refFlat.txt.gz \
#        input/files/L8_LED60_1_L1_1.fq.gz input/files/L8_noUV_L1_1.fq.gz
#
# Optional environment variables: CHROM (default chr21), NREADS (default 1000000).
# Then:  ICLIP_CONFIG=test/config.own_data.yaml gwf status
set -euo pipefail

genome=$1; gtf=$2; refflat=$3; shift 3
chrom=${CHROM:-chr21}
nreads=${NREADS:-1000000}
out=test/data

mkdir -p "$out/input" "$out/reference/downloads"

for fq in "$@"; do
    echo "Subsampling $nreads reads from $fq"
    seqtk sample -s 11 "$fq" "$nreads" | gzip > "$out/input/$(basename "$fq")"
done

echo "Extracting $chrom from the reference"
gzip -dc "$genome" > "$out/reference/genome_full.fa"
samtools faidx "$out/reference/genome_full.fa" "$chrom" | gzip > "$out/reference/downloads/test_genome.fa.gz"
rm -f "$out/reference/genome_full.fa" "$out/reference/genome_full.fa.fai"
gzip -dc "$gtf" | awk -v c="$chrom" '$1 == c' | gzip > "$out/reference/downloads/test_annotation.gtf.gz"
gzip -dc "$refflat" | awk -v c="$chrom" '$3 == c' | gzip > "$out/reference/downloads/test_refFlat.txt.gz"

echo "Done. Test data are in $out/"
