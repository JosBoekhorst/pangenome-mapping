#!/usr/bin/python3
import sys

def load_txt(name):
    with open(name, 'r') as f:
        lines = f.read()
    return lines


def get_OGs(name):
    lines = load_txt(name)
    lines = lines.split('\n')[1:]  # skip header
    locus2OG = {}
    for line in lines:
        lineg = line.split('\t')
        OG = lineg[0]
        loci = lineg[1:-1]
        loci = ' '.join(loci).split()
        for locus in loci:
            locus2OG[locus] = OG
    return locus2OG


# settings


mapping_file = sys.argv[1] # the featurecounts output
if len(sys.argv) == 3:
    OG_file = sys.argv[2]
else:
    OG_file = "matrix_annotated.txt"

locus2OG = get_OGs(OG_file)

lines = load_txt(mapping_file).rstrip().split('\n')[1:]  # first lines is featurecounts ccommand
header = lines[0].split('\t')
samples = header[6:]
total_counts = {}
OG_counts = {}
non_CDS = set([])

for sample in samples:
    total_counts[sample] = 0

for line in lines[1:]:  # skip header
    lineg = line.split('\t')
    locus = lineg[0].replace('_gene', '')
    try:
        OG = locus2OG[locus]

    except KeyError:
        non_CDS.add(locus)
        OG = "NonCDS"

    if OG not in OG_counts:
        OG_counts[OG] = {}
    for i, sample in enumerate(samples):
        count = float(lineg[i + 6])
        if sample not in OG_counts[OG]:
            OG_counts[OG][sample] = 0
        OG_counts[OG][sample] += count
        total_counts[sample] += count

output = open("non_CDS.txt", 'w')
output.write('\n'.join(list(non_CDS)))
output.close()

print('\t'.join(["OG"] + samples))

for OG in OG_counts:
    line = [OG]
    for sample in samples:
        line.append(f"{OG_counts[OG][sample]}")
    print('\t'.join(line))
