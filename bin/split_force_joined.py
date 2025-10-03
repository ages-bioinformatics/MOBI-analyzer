#!/usr/bin/env python

import sys
from Bio import SeqIO

infile = sys.argv[1]

read1 = []
read2 = []

for record in SeqIO.parse(infile, "fasta"):
    split_loc = record.seq.find("NNNNNNNNNN")
    if split_loc > -1:
        read1.append(record[:split_loc])
        r2_entry = record[split_loc+10:]
        r2_entry.id = record.id
        read2.append(r2_entry)
    else:
        read1.append(record)

outfile_name_base = infile.replace(".fasta","")

if len(read2) > 0:
    SeqIO.write(read1, outfile_name_base + "_R1.fasta", "fasta")
    SeqIO.write(read2, outfile_name_base + "_R2.fasta", "fasta")
elif len(read1) > 0:
    SeqIO.write(read1, outfile_name_base + "_single.fasta", "fasta")

