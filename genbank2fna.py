#!/usr/bin/env python3
"""
This script takes as input a genbank file and writes the DNA sequences to a multi-sequence fasta file.
"""

import getopt
import sys
from Bio import SeqIO


def get_options(options, arguments, compulsory):
    """Generic commandline option parsing"""
    argv = sys.argv[1:]
    try:
        opts, leftover = getopt.getopt(argv, arguments, [])
    except getopt.GetoptError:
        usage()
        sys.exit(2)
    if leftover:
        usage()
        sys.exit(2)
    for opt, arg in opts:
        options[opt] = arg
    for element in compulsory:
        if not '-' + element in list(options.keys()):
            usage()
            sys.exit(2)
    return options


def usage():
    sys.stderr.write(
        'Use: %s -i <infile.gbk> [-o <outfile.fna>]\nIf -o is not provided, output will be infile.fna (only works if extension of infile was gbk)\n' %
        sys.argv[0])


# main program
arguments = 'i:o:'
compulsory = ['i']
options = {}

if __name__ == '__main__':
    options = get_options(options, arguments, compulsory)
    infile = options['-i']
    if '-o' not in options:
        outfile = infile.replace('.gbk', '.fna')
    else:
        outfile = options['-o']
    if outfile == infile:
        sys.stderr.write("ERROR: infile same as outfile, aborting\n")
        sys.exit(2)
    SeqIO.convert(infile, "genbank", outfile, "fasta")
