#!/usr/bin/env python3
"""Barcode frequency QC (Busch et al. 2020, section 3.2.3).

Counts the experimental barcode (the y-mer after the first UMI) in every read of
a quality-filtered FASTQ file (plain or gzipped). Writes all counts to a TSV file
and plots the 2 x n most frequent barcodes, where n is the number of expected
barcodes. Expected barcodes are coloured, unexpected ones are grey and labelled
with their Hamming distance to the closest expected barcode.

Usage:
  barcode_qc.py --umi1 5 --barcode-length 6 --expected TGGTCA,TACAAG \
                in.fastq.gz out.png out.tsv
"""
import argparse
import gzip
from collections import Counter

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def open_text(path):
    return gzip.open(path, 'rt') if path.endswith('.gz') else open(path)


def count_barcodes(path, umi1, length):
    counts = Counter()
    with open_text(path) as fh:
        for i, line in enumerate(fh):
            if i % 4 == 1:
                counts[line[umi1:umi1 + length]] += 1
    return counts


def hamming(a, b):
    return sum(x != y for x, y in zip(a, b)) + abs(len(a) - len(b))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--umi1', type=int, required=True, help='length of the first UMI segment')
    ap.add_argument('--barcode-length', type=int, required=True, help='length of the experimental barcode')
    ap.add_argument('--expected', default='', help='comma-separated expected barcodes')
    ap.add_argument('fastq')
    ap.add_argument('out_png')
    ap.add_argument('out_tsv')
    a = ap.parse_args()

    expected = [b for b in a.expected.upper().split(',') if b]
    counts = count_barcodes(a.fastq, a.umi1, a.barcode_length)
    total = sum(counts.values())

    with open(a.out_tsv, 'w') as out:
        out.write('barcode\tcount\tfraction\texpected\tmin_hamming_to_expected\n')
        for bc, n in counts.most_common():
            dist = min((hamming(bc, e) for e in expected), default='NA')
            out.write(f'{bc}\t{n}\t{n / total if total else 0:.6f}\t{bc in expected}\t{dist}\n')

    top = counts.most_common(max(2 * len(expected), 10))
    labels = [bc for bc, _ in top]
    values = [n / 1e6 for _, n in top]
    colours = ['tab:blue' if bc in expected else 'tab:grey' for bc in labels]
    fig, ax = plt.subplots(figsize=(max(6, 0.6 * len(labels)), 4.5))
    ax.bar(range(len(labels)), values, color=colours)
    ax.set_xticks(range(len(labels)))
    ax.set_xticklabels(
        [bc if bc in expected else f'{bc}\n(d={min((hamming(bc, e) for e in expected), default="?")})'
         for bc in labels], rotation=70, fontsize=8)
    ax.set_xlabel('Experimental barcode (blue = expected)')
    ax.set_ylabel('Reads (millions)')
    ax.set_title(f'Most frequent barcodes ({total:,} reads)')
    fig.tight_layout()
    fig.savefig(a.out_png, dpi=150)

    missing = [e for e in expected if e not in dict(top)]
    if missing:
        print('WARNING: expected barcodes not among the most frequent:', ', '.join(missing))


if __name__ == '__main__':
    main()
