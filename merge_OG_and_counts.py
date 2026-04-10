#!/usr/bin/env python3
"""
Combine orthology and featurecounts results of pangenome workflow
"""

import argparse
import sys


def get_names(filename):
    """get species for every taxon (i.e., genbank file)"""
    names = {}
    all_strains = []
    with open(filename, 'r') as f:
        lines = f.readlines()
        for line in lines:
            name, species = line.strip().split('\t')
            all_strains.append(name)
            if species not in names:
                names[species] = []
            names[species].append(name)
    return names, all_strains


def get_lengths(filename):
    """read OG length info, add coefficient of variation"""
    OGs = {}
    with open(filename, 'r') as f:
        lines = f.readlines()
    for line in lines[1:]:
        lineg = line.split()
        OG = lineg[0]
        average = float(lineg[1])
        stdev = float(lineg[2])
        variation = stdev / average
        OGs[OG] = {}
        OGs[OG]['avg'] = average
        OGs[OG]['variation'] = variation
    return OGs


def get_counts(filename):
    """read featurecounts output"""
    counts = {}
    total_counts = {}
    with open(filename, 'r') as f:
        lines = f.readlines()
    samples = lines[0].strip().split('\t')[1:]
    for sample in samples:
        total_counts[sample] = 0
    for line in lines[1:]:
        lineg = line.split('\t')
        OG = lineg[0]
        counts[OG] = {}
        for i, sample in enumerate(samples):
            counts[OG][sample] = float(lineg[i + 1])
            total_counts[sample] += float(lineg[i + 1])
    return counts, samples, total_counts


def get_matrix(filename):
    """read orthology matrix file"""
    OGs = {}
    with open(filename, 'r') as f:
        lines = f.readlines()
    strains = lines[0].split('\t')[1:-1]
    for line in lines[1:]:
        lineg = line.strip().split('\t')
        OG = lineg[0]
        function = lineg[-1]
        OGs[OG] = {}
        OGs[OG]['function'] = function
        OGs[OG]['counts'] = {}
        for i, strain in enumerate(strains):
            count = len(lineg[i + 1].split())
            OGs[OG]['counts'][strain] = count
    return OGs


def to_TPM(counts, lengths, samples):
    total_RPKs = {}
    for sample in samples:
        total_RPKs[sample] = []
        for OG in lengths:  # do "in counts" to include the NonCDS!
            total_RPKs[sample].append(counts[OG][sample] / lengths[OG]['avg'] / 1000)
        total_RPKs[sample] = sum(total_RPKs[sample]) / 1000000
    TPMs = {}
    for OG in lengths:
        TPMs[OG] = {}
        for sample in samples:
            TPMs[OG][sample] = counts[OG][sample] / lengths[OG]['avg'] / 1000 / total_RPKs[sample]
    return TPMs


def add_unseen_OG_counts_to_featurecounts(counts, matrix, samples):
    """add OGs non seen by featurecounts to the counts matrix"""
    # counts[OG][sample]
    # OGs[OG]
    for OG in matrix:
        if OG not in counts:
            counts[OG] = {}
            for sample in samples:
                counts[OG][sample] = 0
    return counts


description = "Combine orthology and featurecounts results of pangenome workflow"

# main program
if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=description, add_help=True,
                                     formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument('-m', dest='matrix', help='orthology matrix file', default="matrix_annotated.txt")
    parser.add_argument('-f', dest='featurecounts', help='featurecounts file', default="featurecounts_per_OG.txt")
    parser.add_argument('-n', dest='names', help='taxon name to species table', default="genbank_species_table.txt")
    parser.add_argument('-l', dest='lengths', help='OG lengths file', default="OG_lengths.txt")
    parser.add_argument('-o', dest='outname', help='output file', default="std")
    parser.add_argument('-c', dest='countname', help='output file for counts', default="NA")

    options = vars(parser.parse_args())
    outlines = []

    # reading the input bits
    names, all_strains = get_names(options['names'])
    lengths = get_lengths(options['lengths'])
    featurecounts, samples, total_counts = get_counts(options['featurecounts'])
    matrix = get_matrix(options['matrix'])

    featurecounts = add_unseen_OG_counts_to_featurecounts(featurecounts, matrix, samples)

    TPMs = to_TPM(featurecounts, lengths, samples)

    header = ["OG", "function", "variation", "length", "single_copy"]
    select_columns = ['present', 'core', 'pan', 'core_unique', 'pan_unique']

    # building the headers
    # the OG stuff
    for species in names:
        for i in range(len(names[species])):
            header.append(species)
        for element in select_columns:
            header.append(species)
    # the count stuff
    norm_variants = ["raw_counts", "TPM"]
    for element in norm_variants:
        header.append("")
        for i in range(len(samples)):
            header.append(element)

    header_strains = ["OG", "function", "variation", "length", "single_copy"]
    for species in names:
        for strain in names[species]:
            header_strains.append(strain)
        for element in select_columns:
            header_strains.append(element)
    for i in range(len(norm_variants)):
        header_strains.append(" ")
        header_strains += samples

    outlines.append('\t'.join(header))
    outlines.append('\t'.join(header_strains))

    OGs = list(matrix.keys())
    OGs.sort()
    species_unique_core = {}
    species_unique_pan = {}
    for species in names:
        species_unique_core[species] = 0
        species_unique_pan[species] = 0
    OG_for_counting = {}

    for OG in OGs:
        OG_for_counting[OG] = set([])
        counts = list(matrix[OG]['counts'].values())
        if len([element for element in counts if element > 1]) != 0:
            single_copy = 0
        else:
            single_copy = 1
        line = [OG, matrix[OG]['function'], "%.4f" % lengths[OG]['variation'], "%.4f" % lengths[OG]['avg'],
                str(single_copy)]
        for species in names:
            for strain in names[species]:
                line.append(str(matrix[OG]['counts'][strain]))

            try:
                own = list([matrix[OG]['counts'][strain] for strain in names[species]])
                others = list([matrix[OG]['counts'][strain] for strain in all_strains if strain not in names[species]])
            except KeyError:
                sys.stderr.write("Inconsisten species names, does the species table perhaps include the .gbk bit?\n")
                sys.exit(1)

            if sum(own) == 0:
                present = 0
            else:
                present = 1
                OG_for_counting[OG].add(species)

            # core
            if len([element for element in own if element > 0]) == len(own):
                core = 1
                if sum(others) == 0:
                    core_unique = 1
                    species_unique_core[species] += 1
                else:
                    core_unique = 0
            else:
                core = 0
                core_unique = 0
            # pan
            if len([element for element in own if element > 0]) > 0 and len(
                    [element for element in own if element > 0]) != len(own):
                pan = 1
                if sum(others) == 0:
                    pan_unique = 1
                    species_unique_pan[species] += 1
                else:
                    pan_unique = 0
            else:
                pan = 0
                pan_unique = 0

            line.append(str(present))
            line.append(str(core))
            line.append(str(pan))
            line.append(str(core_unique))
            line.append(str(pan_unique))

        # raw counts
        line.append(" ")
        for sample in samples:
            if OG in featurecounts:
                line.append(str(featurecounts[OG][sample]))
            else:
                line.append("0")

        # TPM
        line.append(" ")
        for sample in samples:
            line.append(str(TPMs[OG][sample]))

        outlines.append('\t'.join(line))

    if options['outname'] == "std":
        print('\n'.join(outlines))
    else:
        with open(options['outname'], 'w') as f:
            f.write('\n'.join(outlines))

    # optional: write the shared-by statistics to separate outfile
    if options['countname'] != "NA":
        shared_by = {}
        for i in range(len(names) + 1):
            shared_by[i] = 0
        for OG in OGs:
            nr = len(list(OG_for_counting[OG]))
            shared_by[nr] += 1

        with open(options['countname'], 'w') as f:
            for species in names:
                f.write(f"{species}_unique_core\t{species_unique_core[species]}\n")
                f.write(f"{species}_unique_pan\t{species_unique_pan[species]}\n")
            f.write('\n')
            for i in range(len(names)):
                f.write(f"Shared_by_{i + 1}\t{shared_by[i + 1]}\n")

    sys.exit()
