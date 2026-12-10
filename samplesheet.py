"""Read the tab-separated iCLIP sample sheet (input/Sample_info_iCLIP.txt).

The sheet has a block of key/value lines (Organism, Maximum read length, ...),
followed by a header line that starts with "File name" and one row per sample.
Rows are read until the first row with an empty file name (or a note starting
with * or #). Columns are found by
their header text, so extra columns or a different number of empty rows do not
matter.

Check a sheet before running the workflow:

    python samplesheet.py input/Sample_info_iCLIP.txt [input/files]
"""

import os
import re
from dataclasses import dataclass, field


class SampleSheetError(Exception):
    pass


YES = ('yes', 'y', 'true', 'uv', 'x')
NO = ('no', 'n', 'false', '')


@dataclass
class Sample:
    fastq: str          # raw FASTQ file name, e.g. L8_LED60_1_L1_1.fq.gz
    name: str           # sample name after demultiplexing, e.g. L8_LED60_1
    genotype: str
    barcode: str        # UMI1 + experimental barcode + UMI2, e.g. NNNNNTGGTCANNNN
    adapter: str
    uv: bool            # Treatment column: Yes = UV crosslinked
    peak_call: bool     # "Used for peak calling" column: Y
    condition: str = ''

    @property
    def stem(self):
        """Raw FASTQ file name without .fastq.gz/.fq.gz/.fastq/.fq."""
        return strip_fastq_ext(self.fastq)


@dataclass
class SampleSheet:
    organism: str
    max_read_length: int
    samples: list = field(default_factory=list)
    peak_column_used: bool = False   # True if any sample is marked Y for peak calling

    # Barcode layout, taken from the first sample (all must be the same)
    umi1_length: int = 0
    barcode_length: int = 0
    umi2_length: int = 0

    @property
    def barcode_region_length(self):
        return self.umi1_length + self.barcode_length + self.umi2_length

    @property
    def trimmed_read_length(self):
        """Maximum read length after removal of the UMI+barcode region."""
        return self.max_read_length - self.barcode_region_length

    @property
    def fastq_files(self):
        """Raw FASTQ files in sheet order, without duplicates."""
        seen = []
        for s in self.samples:
            if s.fastq not in seen:
                seen.append(s.fastq)
        return seen

    def samples_in(self, fastq):
        return [s for s in self.samples if s.fastq == fastq]

    @property
    def conditions(self):
        out = {}
        for s in self.samples:
            out.setdefault(s.condition, []).append(s)
        return out

    @property
    def adapters(self):
        seen = []
        for s in self.samples:
            if s.adapter not in seen:
                seen.append(s.adapter)
        return seen

    @property
    def pureclip_groups(self):
        """Groups of samples that PureCLIP is run on (replicates are merged first).

        If at least one sample is marked Y in "Used for peak calling", only the samples
        marked Y are used: one group per condition, plus 'all_UV' with every marked
        UV sample when those come from more than one condition. If the column is empty for
        every sample, all conditions are used (the behaviour of version 1.0).
        """
        if self.peak_column_used:
            chosen = [s for s in self.samples if s.peak_call]
        else:
            chosen = list(self.samples)
        groups = {}
        for s in chosen:
            groups.setdefault(s.condition, []).append(s)
        uv = [s for s in chosen if s.uv]
        if len({x.condition for x in uv}) > 1:   # only if it differs from every condition
            groups['all_UV'] = uv
        return groups


FASTQ_EXT = re.compile(r'\.(fastq|fq)(\.gz)?$')


def strip_fastq_ext(name):
    return FASTQ_EXT.sub('', name)


def condition_from_name(name):
    """L8_LED60_1 -> L8_LED60 (drop a trailing _<replicate number>)."""
    return re.sub(r'[_-]\d+$', '', name)


def target_safe(name):
    """gwf target names may only contain letters, digits and _."""
    return ''.join(c if c.isalnum() else '_' for c in str(name))


def split_barcode(barcode):
    """NNNNNTGGTCANNNN -> (5, 6, 4)."""
    m = re.fullmatch(r'(N*)([ACGT]+)(N*)', barcode.upper())
    if not m:
        raise SampleSheetError(
            f'Barcode "{barcode}" must look like NNNN<ACGT barcode>NNNN')
    return len(m.group(1)), len(m.group(2)), len(m.group(3))


def _find_col(header, *keys, required=True):
    for i, h in enumerate(header):
        hl = h.strip().lower()
        if any(k in hl for k in keys):
            return i
    if required:
        raise SampleSheetError(f'No column matching {keys} in header: {header}')
    return None


def _yes_no(value, what, line):
    v = value.strip().lower()
    if v in YES:
        return True
    if v in NO:
        return False
    raise SampleSheetError(
        f'line {line}: "{value}" in column "{what}" is not understood; use Yes or No (Y/N)')


def read_sample_sheet(path):
    with open(path, newline='') as fh:
        lines = [ln.rstrip('\r\n') for ln in fh]
    rows = [ln.split('\t') for ln in lines]

    meta = {}
    header_idx = None
    for i, row in enumerate(rows):
        cells = [c.strip() for c in row]
        if any(c.lower().startswith('file name') for c in cells):
            header_idx = i
            break
        nonempty = [c for c in cells if c]
        if len(nonempty) >= 2:
            meta[nonempty[0].lower()] = nonempty[1]
    if header_idx is None:
        raise SampleSheetError(f'{path}: no header line starting with "File name"')

    def meta_value(*keys):
        for k, v in meta.items():
            if any(key in k for key in keys):
                return v
        raise SampleSheetError(f'{path}: missing "{keys[0]}" line')

    organism = meta_value('organism')   # informational only
    try:
        max_len = int(meta_value('maximum read length'))
    except ValueError:
        raise SampleSheetError(f'{path}: "Maximum read length" must be a number')

    header = rows[header_idx]
    c_file = _find_col(header, 'file name')
    c_name = _find_col(header, 'sample name')
    c_geno = _find_col(header, 'genotype')
    c_bc = _find_col(header, 'umi+barcode', 'barcode')
    c_ad = _find_col(header, 'adapter')
    c_trt = _find_col(header, 'treatment')
    c_peak = _find_col(header, 'peak', 'peal', 'calling')
    c_cond = _find_col(header, 'condition', required=False)   # optional column

    sheet = SampleSheet(organism=organism, max_read_length=max_len)
    for offset, row in enumerate(rows[header_idx + 1:]):
        line = header_idx + 2 + offset
        row = row + [''] * (len(header) - len(row))
        fastq = row[c_file].strip()
        if not fastq or fastq[0] in '*#' or ' ' in fastq:
            break   # end of the sample table (empty row or a note such as "*File name: ...")
        if not FASTQ_EXT.search(fastq):
            raise SampleSheetError(
                f'{path} line {line}: file name "{fastq}" does not end in .fq.gz or .fastq.gz')
        name = row[c_name].strip()
        barcode = row[c_bc].strip().upper()
        adapter = row[c_ad].strip().upper()
        for value, what in ((name, 'Sample name'), (barcode, 'UMI+Barcode+UMI'), (adapter, 'Adapter')):
            if not value:
                raise SampleSheetError(f'{path} line {line}: empty "{what}" for {fastq}')
        if not re.fullmatch(r'[ACGTN]+', adapter):
            raise SampleSheetError(
                f'{path} line {line}: adapter "{adapter}" may only contain A, C, G, T and N')
        condition = row[c_cond].strip() if c_cond is not None else ''
        try:
            uv = _yes_no(row[c_trt], 'Treatment', line)
            peak = _yes_no(row[c_peak], 'Used for peak calling', line)
        except SampleSheetError as e:
            raise SampleSheetError(f'{path} {e}')
        sheet.samples.append(Sample(
            fastq=fastq, name=name, genotype=row[c_geno].strip(), barcode=barcode, adapter=adapter,
            uv=uv, peak_call=peak, condition=condition or condition_from_name(name)))

    if not sheet.samples:
        raise SampleSheetError(f'{path}: no samples listed')

    names = [s.name for s in sheet.samples]
    dups = {n for n in names if names.count(n) > 1}
    if dups:
        raise SampleSheetError(f'{path}: duplicate sample names {sorted(dups)}')
    for group in (names, sorted({s.condition for s in sheet.samples})):
        safe = {}
        for n in group:
            safe.setdefault(target_safe(n), set()).add(n)
        clashes = [sorted(v) for v in safe.values() if len(v) > 1]
        if clashes:
            raise SampleSheetError(
                f'{path}: names that differ only in punctuation give the same job name: {clashes}')

    sheet.peak_column_used = any(s.peak_call for s in sheet.samples)

    layouts = {split_barcode(s.barcode) for s in sheet.samples}
    if len(layouts) != 1:
        raise SampleSheetError(
            f'{path}: all UMI+barcode entries must have the same layout, found {sorted(layouts)}')
    sheet.umi1_length, sheet.barcode_length, sheet.umi2_length = layouts.pop()

    for fq in sheet.fastq_files:
        bcs = [s.barcode for s in sheet.samples_in(fq)]
        if len(set(bcs)) != len(bcs):
            raise SampleSheetError(f'{path}: two samples in {fq} have the same barcode')

    if sheet.trimmed_read_length < 2:
        raise SampleSheetError(f'{path}: maximum read length is shorter than the barcode region')
    return sheet


def check_fastq_files(sheet, fastq_dir):
    """Return a list of problems (empty if every listed FASTQ exists)."""
    problems = []
    for f in sheet.fastq_files:
        if not os.path.exists(os.path.join(fastq_dir, f)):
            problems.append(f'missing FASTQ: {os.path.join(fastq_dir, f)}')
    return problems


def describe(sheet):
    """Human-readable summary of what the workflow will do with this sheet."""
    out = [f'Organism: {sheet.organism} (informational only)',
           f'Maximum read length {sheet.max_read_length}; UMI1/barcode/UMI2 = '
           f'{sheet.umi1_length}/{sheet.barcode_length}/{sheet.umi2_length}; '
           f'reads are at most {sheet.trimmed_read_length} nt after trimming',
           '', 'Samples (FASTQ, sample, condition, UV, used for peak calling):']
    for s in sheet.samples:
        out.append(f'  {s.fastq}\t{s.name}\t{s.condition}\t{"yes" if s.uv else "no"}\t'
                   f'{"Y" if s.peak_call else "N"}')
    out += ['', 'PureCLIP runs (replicates are merged):']
    if not sheet.peak_column_used:
        out.append('  ("Used for peak calling" is empty for every sample, so every condition is used)')
    for g, members in sheet.pureclip_groups.items():
        out.append(f'  {g}: {", ".join(m.name for m in members)}')
    return '\n'.join(out)


if __name__ == '__main__':
    import sys
    if len(sys.argv) not in (2, 3):
        sys.exit('usage: python samplesheet.py <sample sheet> [<FASTQ folder>]')
    try:
        s = read_sample_sheet(sys.argv[1])
    except SampleSheetError as e:
        sys.exit(f'ERROR: {e}')
    print(describe(s))
    if len(sys.argv) == 3:
        problems = check_fastq_files(s, sys.argv[2])
        print('\nFASTQ files: ' + ('all found' if not problems else '\n  ' + '\n  '.join(problems)))
        if problems:
            sys.exit(1)
