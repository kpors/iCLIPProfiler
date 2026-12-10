"""gwf workflow for iCLIP data, following Busch et al. (2020) Methods 178:49-62.

    gwf status            # what will run
    gwf run               # submit (set the backend once: gwf config set backend slurm)

Settings live in config.yaml (or the file named by $ICLIP_CONFIG), samples in the
sample sheet (see README.md). Check the sample sheet first with
    python samplesheet.py input/Sample_info_iCLIP.txt input/files
"""
import os
import sys

import yaml
from gwf import Workflow

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from samplesheet import (read_sample_sheet, check_fastq_files, strip_fastq_ext,  # noqa: E402
                         target_safe, SampleSheetError)
import templates as T  # noqa: E402

__version__ = '1.1.0'

#######################################################################
# Configuration
#######################################################################

DEFAULTS = {
    'account': '',
    'sample_sheet': 'input/Sample_info_iCLIP.txt',
    'fastq_dir': 'input/files',
    'reference_dir': 'reference',
    'genome_fasta': None,
    'annotation_gtf': None,
    'refflat': None,
    'star_index': '',
    'tmp_dir': 'tmp',
    'output_dir': 'output',
    'min_barcode_quality': 10,
    'phred_offset': 33,
    'min_read_length': 18,
    'adapter_error_rate': 0.1,
    'adapter_min_overlap': 1,
    'flexbar_extra': '-q TAIL -qf i1.8 -qt 30 --version-check OFF',
    'star_threads': 8,
    'star_index_extra': '',
    'umi_method': 'unique',
    'pureclip_env': 'iclipprofiler_pureclip',
    'pureclip_extra': '',
    'pureclip_threads': 24,
    'deseq2_env': 'iclipprofiler_deseq2',
    'resources': {},
}
REQUIRED = [k for k, v in DEFAULTS.items() if v is None]

CONFIG_FILE = os.path.abspath(os.environ.get('ICLIP_CONFIG', os.path.join(HERE, 'config.yaml')))
CONFIG_DIR = os.path.dirname(CONFIG_FILE)


def load_config(path):
    try:
        with open(path) as fh:
            user = yaml.safe_load(fh) or {}
    except FileNotFoundError:
        sys.exit(f'Config file not found: {path}')
    unknown = sorted(set(user) - set(DEFAULTS))
    if unknown:
        print(f'WARNING: {path}: unknown setting(s) {unknown} are ignored (typo?)', file=sys.stderr)
    missing = [k for k in REQUIRED if not user.get(k)]
    if missing:
        sys.exit(f'{path}: missing required setting(s): {", ".join(missing)}')
    if user.get('umi_method', 'unique') not in ('unique', 'directional', 'percentile', 'cluster',
                                                'adjacency'):
        sys.exit(f'{path}: umi_method must be one of unique, directional, percentile, cluster, adjacency')
    out = dict(DEFAULTS)
    out.update({k: v for k, v in user.items() if v is not None})
    for k in ('star_index_extra', 'flexbar_extra', 'pureclip_extra', 'account', 'star_index'):
        out[k] = out[k] or ''
    return out


cfg = load_config(CONFIG_FILE)


def path(p):
    """Config paths: absolute as given, relative ones from the config file's folder."""
    return p if os.path.isabs(p) else os.path.normpath(os.path.join(CONFIG_DIR, p))


def resources(step):
    """Memory/walltime for a step: the template default, overridden by config 'resources'."""
    return dict(cfg['resources'].get(step) or {})


defaults = {'account': cfg['account']} if cfg['account'] else {}
# Jobs run in the run folder (the config file's folder). gwf keeps its state in the folder of the
# workflow file it is given: a run folder made by new_run.py has its own small workflow.py for that.
gwf = Workflow(working_dir=CONFIG_DIR, defaults=defaults)


def add(name, template, step):
    return gwf.target_from_template(name=name, template=template, **resources(step))


#######################################################################
# Samples and folders
#######################################################################

SHEET_FILE = path(cfg['sample_sheet'])
FASTQ_DIR = path(cfg['fastq_dir'])
try:
    sheet = read_sample_sheet(SHEET_FILE)
except (SampleSheetError, FileNotFoundError) as e:
    sys.exit(f'Sample sheet problem: {e}')
problems = check_fastq_files(sheet, FASTQ_DIR)
if problems:
    sys.exit('Sample sheet and input folder do not match:\n  ' + '\n  '.join(problems))

REF = path(cfg['reference_dir'])
TMP = path(cfg['tmp_dir'])
OUT = path(cfg['output_dir'])
LISTS = os.path.join(TMP, 'lists')
QC = os.path.join(OUT, 'quality_reports')
FASTQC = os.path.join(QC, 'fastqc')
INFO = os.path.join(OUT, 'pipeline_info')
# Created already by 'gwf status', because the helper files below are written at once.
os.makedirs(LISTS, exist_ok=True)


def gunzipped(name):
    return name[:-3] if name.endswith('.gz') else name


def write_if_changed(file, text):
    """Write small helper files only when their content changes, so gwf does not
    see them as new and rerun everything downstream."""
    if os.path.exists(file):
        with open(file) as fh:
            if fh.read() == text:
                return file
    with open(file, 'w') as fh:
        fh.write(text)
    return file


def target(*parts):
    return '_'.join(target_safe(p) for p in parts)


#######################################################################
# 0) Reference
#######################################################################

def reference_file(key):
    """Resolve a reference setting and add an unzip target when it is a .gz file."""
    value = cfg[key]
    if os.path.isabs(value) or '/' in value:
        src = path(value)
    else:
        src = os.path.join(REF, 'downloads', value)
    if not src.endswith('.gz'):
        return src
    dest = os.path.join(REF, gunzipped(os.path.basename(src)))
    add(target('unzip', gunzipped(os.path.basename(src))), T.unzip_reference(src, dest), 'unzip_reference')
    return dest


genome_fa = reference_file('genome_fasta')
annotation_gtf = reference_file('annotation_gtf')
refflat = reference_file('refflat')
rrna_intervals = os.path.join(REF, 'rRNA.interval_list')

# sjdbOverhang = longest possible read after removal of the UMI+barcode region, minus 1
sjdb_overhang = sheet.trimmed_read_length - 1

if cfg['star_index']:
    star_dir = path(cfg['star_index'])
else:
    star_dir = os.path.join(REF, 'star_index')
    add('star_index',
        T.star_index(genome_fa, annotation_gtf, star_dir, sjdb_overhang,
                     cores=cfg['star_threads'], extra=cfg['star_index_extra']),
        'star_index')
chrom_sizes = os.path.join(star_dir, 'chrNameLength.txt')

add('rrna_intervals', T.rrna_interval_list(annotation_gtf, chrom_sizes, rrna_intervals), 'rrna_intervals')

# Helper files from the sample sheet
adapters_fa = write_if_changed(
    os.path.join(LISTS, 'adapters.fasta'),
    ''.join(f'>adapter{i + 1}\n{a}\n' for i, a in enumerate(sheet.adapters)))
sample_table = write_if_changed(
    os.path.join(LISTS, 'samples.tsv'),
    'sample\tcondition\tgenotype\tuv\n' +
    ''.join(f'{s.name}\t{s.condition}\t{s.genotype}\t{"yes" if s.uv else "no"}\n' for s in sheet.samples))


# Per-sample file names
def demux_fastq(fastq, sample):
    return os.path.join(TMP, 'demux', f'{strip_fastq_ext(fastq)}_barcode_{sample}.fastq.gz')


def clean_fastq(sample):
    return os.path.join(TMP, 'demux', f'{sample}.fq.gz')


def star_bam(sample):
    return os.path.join(TMP, 'mapped', sample, f'{sample}.Aligned.sortedByCoord.out.bam')


def dedup_bam(sample):
    return os.path.join(OUT, 'bam', f'{sample}.duprm.bam')


#######################################################################
# Run information: version, config, sample sheet and software versions
#######################################################################

add('pipeline_info',
    T.pipeline_info(__version__, CONFIG_FILE, SHEET_FILE, INFO,
                    conda_envs=[cfg['pureclip_env'], cfg['deseq2_env']]),
    'pipeline_info')

#######################################################################
# 1) Raw read QC, barcode quality filter, barcode frequencies
#######################################################################

raw_fastqs = [os.path.join(FASTQ_DIR, f) for f in sheet.fastq_files]
raw_fastqc = [os.path.join(FASTQC, strip_fastq_ext(f) + '_fastqc.zip') for f in sheet.fastq_files]
add('fastqc_raw', T.fastqc(raw_fastqs, FASTQC, raw_fastqc, cores=min(8, len(raw_fastqs))), 'fastqc')

qc_files = list(raw_fastqc)

for fastq in sheet.fastq_files:
    stem = strip_fastq_ext(fastq)
    samples = sheet.samples_in(fastq)
    filtered = os.path.join(TMP, 'filtered', f'{stem}.filtered.fq.gz')

    add(target('filter', stem),
        T.filter_reads(
            os.path.join(FASTQ_DIR, fastq),
            os.path.join(TMP, 'filtered', f'{stem}.qualFilterIDs.list'),
            filtered,
            region_length=sheet.barcode_region_length,
            min_quality=cfg['min_barcode_quality'],
            phred_offset=cfg['phred_offset']),
        'filter_reads')

    png = os.path.join(QC, 'barcodes', f'{stem}_barcodefreq.png')
    add(target('barcode_qc', stem),
        T.barcode_qc(
            filtered, png, png.replace('.png', '.tsv'),
            umi1_length=sheet.umi1_length,
            barcode_length=sheet.barcode_length,
            expected_barcodes=[s.barcode[sheet.umi1_length:sheet.umi1_length + sheet.barcode_length]
                               for s in sheet.samples]),
        'barcode_qc')
    qc_files.append(png)

    # 2) Demultiplexing and trimming. Each FASTQ is split into the samples listed for it.
    barcodes_fa = write_if_changed(
        os.path.join(LISTS, f'{stem}.barcodes.fasta'),
        ''.join(f'>{s.name}\n{s.barcode}\n' for s in samples))
    add(target('demultiplex', stem),
        T.demultiplex_trim(
            filtered, barcodes_fa, adapters_fa,
            prefix=os.path.join(TMP, 'demux', stem),
            sample_fastqs=[demux_fastq(fastq, s.name) for s in samples],
            min_read_length=cfg['min_read_length'],
            adapter_error_rate=cfg['adapter_error_rate'],
            adapter_min_overlap=cfg['adapter_min_overlap'],
            extra=cfg['flexbar_extra']),
        'demultiplex')

#######################################################################
# Per sample: clean IDs, map, deduplicate, crosslink tracks, QC
#######################################################################

for s in sheet.samples:
    n = s.name
    add(target('clean_ids', n), T.clean_read_ids(demux_fastq(s.fastq, n), clean_fastq(n)), 'clean_ids')

    trimmed_zip = os.path.join(FASTQC, f'{n}_fastqc.zip')
    add(target('fastqc_trimmed', n), T.fastqc([clean_fastq(n)], FASTQC, [trimmed_zip]), 'fastqc')
    qc_files.append(trimmed_zip)

    # 3) Mapping
    prefix = os.path.join(TMP, 'mapped', n, f'{n}.')
    add(target('star', n),
        T.star_align(clean_fastq(n), star_dir, annotation_gtf, prefix, star_bam(n), sjdb_overhang,
                     cores=cfg['star_threads']),
        'star_align')
    add(target('bam_index', n), T.bam_index(star_bam(n)), 'bam_index')
    qc_files.append(prefix + 'Log.final.out')

    # 4) Duplicate removal and crosslink events
    dedup_log = os.path.join(OUT, 'bam', f'{n}.duprm.log')
    add(target('dedup', n), T.duplicate_remove(star_bam(n), dedup_bam(n), dedup_log, cfg['umi_method']),
        'dedup')
    qc_files.append(dedup_log)

    add(target('bigwig', n),
        T.crosslink_bigwig(
            dedup_bam(n), chrom_sizes, os.path.join(TMP, 'crosslinks', n),
            os.path.join(OUT, 'bigwig', f'{n}.plus.bw'),
            os.path.join(OUT, 'bigwig', f'{n}.minus.bw')),
        'bigwig')

    # 5) Extra QC
    for label, bam in (('raw', star_bam(n)), ('duprm', dedup_bam(n))):
        metrics = os.path.join(QC, 'rnaseq_metrics', f'{n}.{label}.RnaSeqMetrics.txt')
        add(target('rnaseq_metrics', label, n), T.rnaseq_metrics(bam, refflat, rrna_intervals, metrics),
            'rnaseq_metrics')
        qc_files.append(metrics)

    add(target('gene_counts', n),
        T.gene_counts(dedup_bam(n), annotation_gtf, os.path.join(TMP, 'counts', f'{n}.counts.tsv')),
        'gene_counts')

#######################################################################
# All samples: QC summaries
#######################################################################

count_csv = os.path.join(QC, 'gene_counts.csv')
add('merge_counts',
    T.merge_counts([(s.name, os.path.join(TMP, 'counts', f'{s.name}.counts.tsv')) for s in sheet.samples],
                   count_csv),
    'merge_counts')

if len(sheet.samples) > 1:
    add('pca_heatmap',
        T.pca_heatmap(count_csv, sample_table, os.path.join(QC, 'sample_pca_heatmap.pdf'), cfg['deseq2_env']),
        'pca_heatmap')

add('multiqc',
    T.multiqc(qc_files, [QC, os.path.join(TMP, 'demux'), os.path.join(TMP, 'mapped'), os.path.join(OUT, 'bam')],
              QC),
    'multiqc')

#######################################################################
# 6) Peak calling with PureCLIP on merged replicates: one run per condition
#    (samples marked Y in "Used for peak calling"), plus one on all of them
#    that are UV-crosslinked ('all_UV'). See SampleSheet.pureclip_groups.
#######################################################################

for group, members in sheet.pureclip_groups.items():
    merged = os.path.join(OUT, 'bam', f'merged_{group}.bam')
    add(target('pureclip', group),
        T.pureclip(
            [dedup_bam(s.name) for s in members], genome_fa,
            merged_bam=merged,
            sites_bed=os.path.join(OUT, 'peaks', f'PureCLIP.{group}.crosslink_sites.bed'),
            regions_bed=os.path.join(OUT, 'peaks', f'PureCLIP.{group}.crosslink_regions.bed'),
            conda_env=cfg['pureclip_env'],
            threads=cfg['pureclip_threads'],
            extra=cfg['pureclip_extra']),
        'pureclip')
    add(target('bigwig_merged', group),
        T.crosslink_bigwig(
            merged, chrom_sizes,
            os.path.join(TMP, 'crosslinks', f'merged_{group}'),
            os.path.join(OUT, 'bigwig', f'merged_{group}.plus.bw'),
            os.path.join(OUT, 'bigwig', f'merged_{group}.minus.bw')),
        'bigwig')
