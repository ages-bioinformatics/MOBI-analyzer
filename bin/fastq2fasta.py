#!/usr/bin/env python

import sys
from Bio import SeqIO

infile = sys.argv[1]

for record in SeqIO.parse(infile, "fastq"):
    SeqIO.write(record, sys.stdout, "fasta")
