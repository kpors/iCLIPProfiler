#!/usr/bin/env python3
"""Write the read IDs of a FASTQ stream, one per line, without the leading '@'
and without anything after the first whitespace (Busch et al. 2020, 3.2.2).

Usage:  ... | fastq_quality_filter ... | filtered_list.py > ids.list
        filtered_list.py in.fastq > ids.list
"""
import sys


def main():
    fh = open(sys.argv[1]) if len(sys.argv) > 1 and sys.argv[1] != '-' else sys.stdin
    out = sys.stdout
    for i, line in enumerate(fh):
        if i % 4 == 0:
            out.write(line[1:].split(None, 1)[0] + '\n')


if __name__ == '__main__':
    main()
