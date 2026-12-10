#!/usr/bin/env python3
"""Make a Picard interval list of rRNA genes for gatk CollectRnaSeqMetrics.

The header holds one @SQ line per chromosome (from STAR's chrNameLength.txt),
followed by one line per gene whose gene_type (GENCODE) or gene_biotype
(Ensembl) is rRNA or Mt_rRNA.

Usage: mk_ribo_intervals.py annotation.gtf[.gz] chrNameLength.txt out.interval_list
"""
import gzip
import re
import sys

RRNA_TYPES = {'rRNA', 'Mt_rRNA', 'rRNA_pseudogene'}
ATTR = re.compile(r'(\S+) "([^"]*)"')


def open_text(path):
    return gzip.open(path, 'rt') if path.endswith('.gz') else open(path)


def main():
    gtf, chrom_sizes, out_file = sys.argv[1:4]
    chroms = {}
    with open(chrom_sizes) as fh:
        for line in fh:
            f = line.split()
            if len(f) >= 2:
                chroms[f[0]] = f[1]

    n = 0
    with open(out_file, 'w') as out:
        out.write('@HD\tVN:1.6\n')
        for c, length in chroms.items():
            out.write(f'@SQ\tSN:{c}\tLN:{length}\n')
        with open_text(gtf) as fh:
            for line in fh:
                if line.startswith('#'):
                    continue
                f = line.rstrip('\n').split('\t')
                if len(f) < 9 or f[2] != 'gene' or f[0] not in chroms:
                    continue
                attrs = dict(ATTR.findall(f[8]))
                gtype = attrs.get('gene_type', attrs.get('gene_biotype', ''))
                if gtype in RRNA_TYPES:
                    name = attrs.get('gene_name', attrs.get('gene_id', 'rRNA'))
                    out.write(f'{f[0]}\t{f[3]}\t{f[4]}\t{f[6]}\t{name}\n')
                    n += 1
    print(f'{n} rRNA intervals written to {out_file}')


if __name__ == '__main__':
    main()
