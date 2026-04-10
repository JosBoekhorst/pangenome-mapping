#!/usr/bin/env python3
# open fasta file of OG, print average length and get STD

import sys
from Bio import SeqIO
import glob
import numpy

infolder = sys.argv[1]

print('\t'.join(["name","avg_length","stdev","sum(lengths)"]))
for name in glob.glob(infolder + "/*.fnn"):
    fasta = list(SeqIO.parse(name, "fasta"))
    lengths = []
    for element in fasta:
        lengths.append(len(element.seq))
    
    avg_length = sum(lengths)/len(lengths)
    stdev = numpy.std(lengths)
    nice_name = name.split('/')[-1].split('.')[0]
    print(f"{nice_name}\t{avg_length}\t{stdev}\t{sum(lengths)}")
    
    
