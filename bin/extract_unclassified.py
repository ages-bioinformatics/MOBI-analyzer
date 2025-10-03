#!/usr/bin/env python

import argparse
import os
from Bio import SeqIO

parser = argparse.ArgumentParser(description="select sequences by id given in list file from fasta input, writes to current working directory")
parser.add_argument('-i', dest='input', help="directory containing fasta files", required=True)
parser.add_argument('-l', dest='sequencelist', help="flat file with sequence ids newline separated", required=True)


def parse_sequenceid_listfile(filepath):
    with open(filepath, "r") as inf_h:
        ids = [line.strip() for line in inf_h]

    return ids


def filter_fastafile(filepath, sequenceids):
    kept = []
    for record in SeqIO.parse(filepath, "fasta"):
        if record.id not in sequenceids:
            kept.append(record)

    return kept


def main():
    args = parser.parse_args()

    sequence_list = parse_sequenceid_listfile(args.sequencelist)
    for fname in os.listdir(args.input):
        if fname.endswith(".fasta"):
            new_name = fname.replace(".fasta","") + "_unclassified.fasta"
            records = filter_fastafile(args.input+"/"+fname, sequence_list)
            if len(records) > 0:
                SeqIO.write(records, args.input+"/"+new_name, "fasta")

if __name__ == "__main__":
    main()
