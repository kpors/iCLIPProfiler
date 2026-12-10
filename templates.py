#####################################################################################################################
# TEMPLATES FOR iCLIPProfiler (gwf workflow)                                                                        #
# Kristoffer Pors Jakobsen - Heick Jensen Lab, Aarhus University - 2022-2026                                       #
# Implements the pipeline of "iCLIP data analysis: A complete pipeline from sequencing reads to RBP binding sites"  #
# by Anke Busch, Mirko Brüggemann, Stefanie Ebersberger and Kathi Zarnack, Methods 178:49-62 (2020)                 #
# doi:10.1016/j.ymeth.2019.11.008                                                                                   #
#                                                                                                                   #
# Every template takes explicit file paths, so all naming lives in workflow.py. Memory and walltime given here are #
# defaults; config.yaml 'resources' overrides them.                                                                 #
#####################################################################################################################

import os
import shlex

from gwf import AnonymousTarget

# Helper scripts, found relative to this file so the workflow can be run from any folder
SCRIPTS = shlex.quote(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'scripts'))


def q(path):
    """Quote a path for the shell."""
    return shlex.quote(str(path))


def _opts(cores, memory, walltime):
    return {'cores': cores, 'memory': memory, 'walltime': walltime}


def _bash(spec):
    """Run a spec with bash, stopping at the first failing command (also inside pipes).

    gwf's local backend runs specs with /bin/sh, which is dash on Debian/Ubuntu and
    does not know 'set -o pipefail'. A quoted here-document passes the spec unchanged.
    """
    return f"bash -eo pipefail <<'ICLIPPROFILER_SPEC'\n{spec}ICLIPPROFILER_SPEC\n"


def _conda(env):
    """Shell lines that activate another conda environment inside a job."""
    return f'eval "$(conda shell.bash hook)"\nconda activate {shlex.quote(env)}\n'


#########################################################################
# 0) Reference files
#########################################################################

def unzip_reference(gz_file, out_file):
    """Decompress a downloaded reference file (STAR and PureCLIP need plain FASTA/GTF)."""
    inputs = [gz_file]
    outputs = [out_file]
    spec = f'''mkdir -p {q(os.path.dirname(out_file))}
gzip -dc {q(gz_file)} > {q(out_file)}.tmp && mv {q(out_file)}.tmp {q(out_file)}
'''
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=_opts(1, '1g', '02:00:00'), spec=_bash(spec))


def star_index(genome_fa, annotation_gtf, index_dir, sjdb_overhang, cores=16, extra=''):
    """Genome index for STAR (Busch et al. 2020, 3.4). sjdbOverhang = max read length after trimming - 1."""
    inputs = [genome_fa, annotation_gtf]
    outputs = [os.path.join(index_dir, f) for f in ('SA', 'SAindex', 'Genome', 'chrNameLength.txt')]
    spec = f'''mkdir -p {q(index_dir)}
STAR --runMode genomeGenerate --runThreadN {cores} --genomeDir {q(index_dir)} \\
    --genomeFastaFiles {q(genome_fa)} --sjdbGTFfile {q(annotation_gtf)} \\
    --sjdbOverhang {sjdb_overhang} --outFileNamePrefix {q(index_dir)}/ {extra}
'''
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=_opts(cores, '64g', '08:00:00'), spec=_bash(spec))


def rrna_interval_list(annotation_gtf, chrom_sizes, out_file):
    """rRNA interval list for gatk CollectRnaSeqMetrics."""
    inputs = [annotation_gtf, chrom_sizes]
    outputs = [out_file]
    spec = f'python {SCRIPTS}/mk_ribo_intervals.py {q(annotation_gtf)} {q(chrom_sizes)} {q(out_file)}\n'
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=_opts(1, '4g', '01:00:00'), spec=_bash(spec))


#########################################################################
# 1) Quality control of raw reads (Busch et al. 2020, 3.2)
#########################################################################

def fastqc(fastq_files, out_dir, zip_files, cores=1):
    """FastQC on FASTQ files (raw or trimmed)."""
    inputs = list(fastq_files)
    outputs = list(zip_files)
    spec = f'''mkdir -p {q(out_dir)}
fastqc --nogroup --threads {cores} --outdir {q(out_dir)} {" ".join(q(f) for f in fastq_files)}
'''
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=_opts(cores, '4g', '08:00:00'), spec=_bash(spec))


def filter_reads(raw_fastq, ids_file, filtered_fastq, region_length, min_quality, phred_offset=33):
    """Keep reads whose whole UMI+barcode region has Phred >= min_quality (Busch et al. 2020, 3.2.2).

    fastx_trimmer cuts every read to the barcode region, fastq_quality_filter keeps regions with
    100 % of positions >= min_quality, and seqtk subseq takes the full-length reads with those IDs.
    seqtk keeps all IDs in memory: about 64 GB for ~100 million reads. Outputs are written under a
    temporary name first, so a job that is killed leaves no half-written file that gwf would accept.
    """
    inputs = [raw_fastq]
    outputs = [ids_file, filtered_fastq]
    spec = f'''mkdir -p {q(os.path.dirname(ids_file))}
gzip -dcf {q(raw_fastq)} \\
    | fastx_trimmer -Q {phred_offset} -l {region_length} \\
    | fastq_quality_filter -Q {phred_offset} -q {min_quality} -p 100 \\
    | python {SCRIPTS}/filtered_list.py > {q(ids_file + '.tmp')}
seqtk subseq {q(raw_fastq)} {q(ids_file + '.tmp')} | gzip > {q(filtered_fastq + '.tmp')}
mv {q(ids_file + '.tmp')} {q(ids_file)}
mv {q(filtered_fastq + '.tmp')} {q(filtered_fastq)}
'''
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=_opts(1, '64g', '12:00:00'), spec=_bash(spec))


def barcode_qc(filtered_fastq, out_png, out_tsv, umi1_length, barcode_length, expected_barcodes):
    """Frequency of experimental barcodes (Busch et al. 2020, 3.2.3)."""
    inputs = [filtered_fastq]
    outputs = [out_png, out_tsv]
    spec = f'''mkdir -p {q(os.path.dirname(out_png))}
python {SCRIPTS}/barcode_qc.py --umi1 {umi1_length} --barcode-length {barcode_length} \\
    --expected {",".join(expected_barcodes)} {q(filtered_fastq)} {q(out_png)} {q(out_tsv)}
'''
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=_opts(1, '4g', '04:00:00'), spec=_bash(spec))


#########################################################################
# 2) Demultiplexing, barcode and adapter trimming (Busch et al. 2020, 3.3)
#########################################################################

def demultiplex_trim(filtered_fastq, barcodes_fa, adapters_fa, prefix, sample_fastqs,
                     min_read_length, adapter_error_rate, adapter_min_overlap, extra=''):
    """Flexbar: split by barcode (no mismatches), cut the barcode region from the 5' end, move the
    UMI into the read ID (--umi-tags) and trim adapters from the 3' end."""
    inputs = [filtered_fastq, barcodes_fa, adapters_fa]
    outputs = list(sample_fastqs)
    spec = f'''mkdir -p {q(os.path.dirname(prefix))}
flexbar -r {q(filtered_fastq)} --zip-output GZ -b {q(barcodes_fa)} --barcode-unassigned \\
    --barcode-trim-end LTAIL --barcode-error-rate 0 \\
    -a {q(adapters_fa)} --adapter-trim-end RIGHT --adapter-error-rate {adapter_error_rate} \\
    --adapter-min-overlap {adapter_min_overlap} --min-read-length {min_read_length} \\
    --umi-tags {extra} -t {q(prefix)}
'''
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=_opts(4, '8g', '08:00:00'), spec=_bash(spec))


def clean_read_ids(in_fastq, out_fastq):
    """Replace whitespace in read IDs with ':' so STAR keeps the UMI at the end of the ID."""
    inputs = [in_fastq]
    outputs = [out_fastq]
    spec = f'python {SCRIPTS}/rm_whitespace.py {q(in_fastq)} {q(out_fastq)}\n'
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=_opts(1, '2g', '04:00:00'), spec=_bash(spec))


#########################################################################
# 3) Genomic mapping (Busch et al. 2020, 3.4)
#########################################################################

def star_align(fastq, index_dir, annotation_gtf, out_prefix, bam, sjdb_overhang, cores=8):
    """STAR with the paper's settings: no 5' soft-clipping (Extend5pOfRead1), <= 4 % mismatches,
    uniquely mapped reads only. bam must be out_prefix + 'Aligned.sortedByCoord.out.bam'."""
    assert bam == out_prefix + 'Aligned.sortedByCoord.out.bam', bam
    inputs = [fastq, annotation_gtf] + [os.path.join(index_dir, f) for f in ('SA', 'SAindex', 'Genome')]
    outputs = [bam, out_prefix + 'Log.final.out']
    spec = f'''mkdir -p {q(os.path.dirname(out_prefix))}
STAR --runMode alignReads --runThreadN {cores} --genomeDir {q(index_dir)} \\
    --readFilesIn {q(fastq)} --readFilesCommand gunzip -c \\
    --outFileNamePrefix {q(out_prefix)} \\
    --outFilterMismatchNoverReadLmax 0.04 --outFilterMismatchNmax 999 --outFilterMultimapNmax 1 \\
    --alignEndsType Extend5pOfRead1 --sjdbGTFfile {q(annotation_gtf)} --sjdbOverhang {sjdb_overhang} \\
    --outReadsUnmapped Fastx --outSJfilterReads Unique --outSAMtype BAM SortedByCoordinate
'''
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=_opts(cores, '64g', '04:00:00'), spec=_bash(spec))


def bam_index(bam):
    inputs = [bam]
    outputs = [bam + '.bai']
    spec = f'samtools index {q(bam)}\n'
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=_opts(1, '2g', '02:00:00'), spec=_bash(spec))


#########################################################################
# 4) Duplicate removal and crosslink events (Busch et al. 2020, 4.1-4.2)
#########################################################################

def duplicate_remove(bam, dedup_bam, log_file, umi_method='unique'):
    """UMI-tools dedup: reads with the same start and the same UMI are PCR duplicates."""
    inputs = [bam, bam + '.bai']
    outputs = [dedup_bam, dedup_bam + '.bai', log_file]
    spec = f'''mkdir -p {q(os.path.dirname(dedup_bam))}
umi_tools dedup -I {q(bam)} -L {q(log_file)} -S {q(dedup_bam)} --extract-umi-method read_id --method {umi_method}
samtools index {q(dedup_bam)}
'''
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=_opts(1, '16g', '08:00:00'), spec=_bash(spec))


def crosslink_bigwig(dedup_bam, chrom_sizes, work_prefix, plus_bw, minus_bw):
    """Crosslinked nucleotide = position upstream of the read start. bamtobed -> shift 1 nt
    upstream -> 5' end pile-up per strand -> bigWig (Busch et al. 2020, 4.2)."""
    inputs = [dedup_bam, chrom_sizes]
    outputs = [plus_bw, minus_bw]
    w = work_prefix
    spec = f'''export LC_COLLATE=C
mkdir -p {q(os.path.dirname(w))} {q(os.path.dirname(plus_bw))}
bedtools bamtobed -i {q(dedup_bam)} \\
    | bedtools shift -m 1 -p -1 -i stdin -g {q(chrom_sizes)} > {q(w + ".shifted.bed")}
for s in plus minus; do
    if [ "$s" = plus ]; then strand="+"; else strand="-"; fi
    bedtools genomecov -bg -strand "$strand" -5 -i {q(w + ".shifted.bed")} -g {q(chrom_sizes)} \\
        > {q(w)}."$s".bedgraph
    bedSort {q(w)}."$s".bedgraph {q(w)}."$s".sorted.bedgraph
done
bedGraphToBigWig {q(w + ".plus.sorted.bedgraph")} {q(chrom_sizes)} {q(plus_bw)}
bedGraphToBigWig {q(w + ".minus.sorted.bedgraph")} {q(chrom_sizes)} {q(minus_bw)}
'''
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=_opts(1, '8g', '02:00:00'), spec=_bash(spec))


#########################################################################
# 5) Alignment QC (not part of the paper; extra QC)
#########################################################################

def rnaseq_metrics(bam, refflat, rrna_intervals, out_file):
    """gatk/Picard CollectRnaSeqMetrics: where in genes the reads fall, and the rRNA fraction."""
    inputs = [bam, refflat, rrna_intervals]
    outputs = [out_file]
    spec = f'''mkdir -p {q(os.path.dirname(out_file))}
gatk CollectRnaSeqMetrics -I {q(bam)} -O {q(out_file)} --REF_FLAT {q(refflat)} \\
    --RIBOSOMAL_INTERVALS {q(rrna_intervals)} --STRAND_SPECIFICITY FIRST_READ_TRANSCRIPTION_STRAND
'''
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=_opts(1, '8g', '04:00:00'), spec=_bash(spec))


def gene_counts(dedup_bam, annotation_gtf, out_file):
    """Crosslink events per gene with htseq-count (sense strand)."""
    inputs = [dedup_bam, annotation_gtf]
    outputs = [out_file]
    spec = f'''mkdir -p {q(os.path.dirname(out_file))}
htseq-count -f bam -s yes -t exon -i gene_id -c {q(out_file)} {q(dedup_bam)} {q(annotation_gtf)}
'''
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=_opts(1, '8g', '04:00:00'), spec=_bash(spec))


def merge_counts(sample_counts, out_csv):
    """Merge per-sample counts into one CSV. sample_counts: list of (sample, counts file)."""
    inputs = [f for _, f in sample_counts]
    outputs = [out_csv]
    pairs = ' '.join(q(f'{s}={f}') for s, f in sample_counts)
    spec = f'''mkdir -p {q(os.path.dirname(out_csv))}
python {SCRIPTS}/merge_count_list.py {q(out_csv)} {pairs}
'''
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=_opts(1, '4g', '01:00:00'), spec=_bash(spec))


def pca_heatmap(count_csv, sample_table, out_pdf, conda_env):
    """Correlation heatmap and PCA of all samples (DESeq2 + pheatmap, own conda env)."""
    inputs = [count_csv, sample_table]
    outputs = [out_pdf]
    spec = _conda(conda_env) + f'Rscript {SCRIPTS}/pca_heat.R {q(count_csv)} {q(sample_table)} {q(out_pdf)}\n'
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=_opts(1, '8g', '01:00:00'), spec=_bash(spec))


def multiqc(qc_files, search_dirs, out_dir):
    """Collect FastQC, Flexbar, STAR, UMI-tools and Picard reports in one HTML report."""
    inputs = list(qc_files)
    outputs = [os.path.join(out_dir, 'multiqc_report.html')]
    spec = f'multiqc --force --outdir {q(out_dir)} {" ".join(q(d) for d in search_dirs)}\n'
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=_opts(1, '4g', '01:00:00'), spec=_bash(spec))


#########################################################################
# 6) Peak calling with PureCLIP (Busch et al. 2020, 5.1)
#########################################################################

def pureclip(dedup_bams, genome_fa, merged_bam, sites_bed, regions_bed, conda_env, threads=24, extra=''):
    """Merge the replicate BAM files of a group and call crosslink sites with PureCLIP."""
    inputs = list(dedup_bams) + [genome_fa]
    outputs = [merged_bam, merged_bam + '.bai', sites_bed, regions_bed]
    spec = f'''mkdir -p {q(os.path.dirname(merged_bam))} {q(os.path.dirname(sites_bed))}
samtools merge -f -@ {threads} {q(merged_bam)} {" ".join(q(b) for b in dedup_bams)}
samtools index {q(merged_bam)}
''' + _conda(conda_env) + f'''pureclip -i {q(merged_bam)} -bai {q(merged_bam + ".bai")} -g {q(genome_fa)} \\
    -nt {threads} {extra} -o {q(sites_bed)} -or {q(regions_bed)}
'''
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=_opts(threads + 1, '128g', '24:00:00'),
                           spec=_bash(spec))


#########################################################################
# Run information
#########################################################################

def pipeline_info(version, config_file, sample_sheet, out_dir, conda_envs=()):
    """Record the pipeline version, the config and sample sheet used, and the software versions."""
    inputs = [config_file, sample_sheet]
    outputs = [os.path.join(out_dir, f) for f in ('version.txt', 'config.yaml', 'sample_sheet.txt',
                                                   'software_versions.txt')]
    envs = ' '.join(shlex.quote(e) for e in conda_envs)
    spec = f'''mkdir -p {q(out_dir)}
echo "iCLIPProfiler {version}" > {q(outputs[0])}
date >> {q(outputs[0])}
cp {q(config_file)} {q(outputs[1])}
cp {q(sample_sheet)} {q(outputs[2])}
{{
    echo "## main environment"; conda list 2>/dev/null || echo "conda not found"
    for e in {envs}; do echo; echo "## $e"; conda list -n "$e" 2>/dev/null || echo "environment $e not found"; done
}} > {q(outputs[3])}
'''
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=_opts(1, '1g', '00:30:00'), spec=_bash(spec))
