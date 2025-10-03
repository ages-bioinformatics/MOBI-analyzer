#!/usr/bin/env python

from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
from Bio.Seq import Seq
import sys
import argparse
import shutil

parser = argparse.ArgumentParser(description="Handle unjoinable reads by different modes")
parser.add_argument('-1', dest='read1', help="unjoined read1", required=True)
parser.add_argument('-2', dest='read2', help="unjoined read2", required=True)
parser.add_argument('--mode', help="one of: force, read1, drop [default: drop]", required=False, default="drop")
parser.add_argument('--gap_length', help="if mode is gaps, determines the number of Ns introduced between read1 and read2 [default: 10]", default=10)
parser.add_argument('-o', dest='output', help="path to output file", default="force_joined.fastq")

args = parser.parse_args()

if args.mode == "read1":
    shutil.copyfile(args.read1, args.output)
    print("Using read1 for non-overlapping readpairs")
    exit(0)

elif args.mode == "force":
    print(f"Force join by inserting {args.gap_length}Ns")
    r1_handle = SeqIO.parse(args.read1, "fastq")
    r2_handle = SeqIO.parse(args.read2, "fastq")

    dummy = SeqRecord(Seq("N" * args.gap_length))
    dummy.letter_annotations["phred_quality"] = [0 for i in range(0, args.gap_length)]
    output = []
    for r1, r2 in zip(r1_handle, r2_handle):
        join = r1 + dummy + r2.reverse_complement()
        join.id = r1.id
        join.description = ""
        output.append(join)

    SeqIO.write(output, args.output, "fastq")

else:
    with open(args.output, "w"):
        print("Dropped all non-overlapping readpairs") # just stdout, file should be empty!
    exit(0)

