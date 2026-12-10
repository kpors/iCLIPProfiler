#!/usr/bin/env python3
"""Replace whitespace in FASTQ read IDs with ':' so STAR keeps the whole ID,
including the UMI that Flexbar appended (--umi-tags). Only header lines
(every 4th line) are changed. Input and output may be gzipped.

Usage: rm_whitespace.py in.fastq[.gz] out.fastq[.gz]
"""
import gzip
import sys


def open_text(path, mode):
    return gzip.open(path, mode + 't') if path.endswith('.gz') else open(path, mode)


def main():
    src, dst = sys.argv[1], sys.argv[2]
    with open_text(src, 'r') as fin, open_text(dst, 'w') as fout:
        for i, line in enumerate(fin):
            if i % 4 == 0:
                line = line.rstrip('\n').replace(' ', ':').replace('\t', ':') + '\n'
            fout.write(line)


if __name__ == '__main__':
    main()
