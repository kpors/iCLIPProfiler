#!/usr/bin/env python3
"""Merge htseq-count tables (one per sample) into one CSV count matrix.

htseq-count summary rows (__no_feature, __ambiguous, ...) are left out.

Usage: merge_count_list.py out.csv sampleA=countsA.tsv sampleB=countsB.tsv ...
"""
import sys


def read_counts(path):
    counts = {}
    with open(path) as fh:
        for line in fh:
            f = line.split()
            if len(f) >= 2 and not f[0].startswith('__'):
                counts[f[0]] = f[1]
    return counts


def main():
    out_csv = sys.argv[1]
    samples, tables = [], []
    for arg in sys.argv[2:]:
        name, path = arg.split('=', 1)
        samples.append(name)
        tables.append(read_counts(path))
    genes = list(tables[0])
    for t, name in zip(tables[1:], samples[1:]):
        if set(t) != set(genes):
            sys.exit(f'ERROR: gene list of {name} differs from {samples[0]}')
    with open(out_csv, 'w') as out:
        out.write('gene,' + ','.join(samples) + '\n')
        for g in genes:
            out.write(g + ',' + ','.join(t[g] for t in tables) + '\n')


if __name__ == '__main__':
    main()
