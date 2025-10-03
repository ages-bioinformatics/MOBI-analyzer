#!/usr/bin/env python

import sys
from Bio import SeqIO, SeqRecord
from collections import defaultdict
import argparse
import re

parser = argparse.ArgumentParser("removes duplicated, identical sequences and adds sequence count")
parser.add_argument('-i', '--input', help = "Input Fasta File")
parser.add_argument('--min', dest='mincount', help="minimum number of identical sequences to be passed", required=False, default=0)

args = parser.parse_args()

infile = args.input

sizes = defaultdict(int)
names = defaultdict(str)

for count, record in enumerate(SeqIO.parse(infile, "fasta")):
    m = re.match(r"(.*)\((\d+)\)$", record.id)
    if ";size=" in record.id:
        seq_id, size = record.id.split(";size=")
        size = int(size.strip(";"))
        record.id = seq_id
    elif m:
        record.id = m.group(1)
        size = int(m.group(2))

    else:
        size = 1
    sizes[record.seq] += size
    if not record.seq in names:
        names[record.seq] = record.id

records = []
for seq in sizes.keys():
    records.append((SeqRecord.SeqRecord(seq=seq, id=f"{names[seq]};size={sizes[seq]}", description=""), sizes[seq]))

records = sorted(records, key=lambda k: k[1], reverse=True)
records = [r[0] for r in records]

SeqIO.write(records, sys.stdout, "fasta")

sys.stderr.write(f"Unique sequences (Dereplication): {len(records)}\n")
