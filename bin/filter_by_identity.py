#!/usr/bin/env python

import argparse
import os
import sys
import glob
from Bio import SeqIO
import pandas as pd

parser = argparse.ArgumentParser(description="apply size cutoff to cluster")
parser.add_argument('-i', dest='input', help="input fasta file", required=True)
parser.add_argument('--min', dest='min', help="min blast identity to report", default=0.00, type=float, required=False)
parser.add_argument('--max', dest='max', help="max blast identity to report", default=0.99, type=float, required=False)
parser.add_argument('-o', dest='output', help="output fasta file [overwrite input]", required=False)


def filter_fastafile(filepath, sequence_ids_kept):
    kept = []
    if not os.path.exists(filepath):
        return []
    for record in SeqIO.parse(filepath, "fasta"):
        if record.id in sequence_ids_kept:
            kept.append(record)

    return kept


def main():
    args = parser.parse_args()

    inputfile = args.input
    if os.path.exists("BlastN_combined_R1_R2.out.onehit.csv"): # force-join special case
        blast_result = "BlastN_combined_R1_R2.out.onehit.csv"
    else:
        blast_files = glob.glob("BlastN_"+inputfile.replace("_size_filtered.fasta","")+"*.onehit.csv")
        if len(blast_files) > 1:
            sys.stderr.write("Error: multiple Blast-result-Files detected")
            exit(0)
        elif len(blast_files) == 1:
            blast_result = blast_files[0]
        else:
            # no blast hits at all
            blast_result = None
    
    if blast_result:
        df = pd.read_csv(blast_result, sep=";", decimal=",")
        sequence_ids_kept = df[(df["pident"]>=(args.min*100))&(df["pident"]<=(args.max*100))]["qseqid"].to_list()
    else:
        sequence_ids_kept = []

    records = filter_fastafile(inputfile, sequence_ids_kept)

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
