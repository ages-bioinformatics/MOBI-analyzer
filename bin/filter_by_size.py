#!/usr/bin/env python

import argparse
import os
from Bio import SeqIO

parser = argparse.ArgumentParser(description="apply size cutoff to cluster")
parser.add_argument('-i', dest='input', help="input fasta file", required=True)
parser.add_argument('-c', dest='cutoff', help="minimum cluster size cutoff [100]", default=1000, type=int, required=False)
parser.add_argument('-o', dest='output', help="output fasta file [overwrite input]", required=False)


def filter_fastafile(filepath, min_size):
    kept = []
    for record in SeqIO.parse(filepath, "fasta"):
        _, size = record.id.split("size=")
        if int(size.strip(";"))>=int(min_size):
            kept.append(record)

    return kept


def main():
    args = parser.parse_args()

    
    records = filter_fastafile(args.input, args.cutoff)

    if args.output:
        output_path = args.output
    else:
        output_path = args.input

    if len(records) > 0:
        SeqIO.write(records, output_path, "fasta")
    elif not args.output:
        os.remove(args.input)

if __name__ == "__main__":
    main()
