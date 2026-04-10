#!/usr/bin/env python3
"""
Create Excel pie charts of pangemone counts data (part of pangenome workflow)
"""

import argparse
import sys

from openpyxl import Workbook
from openpyxl.chart import PieChart, Reference
from openpyxl.chart.marker import DataPoint


def read_counts(filename):
    names = set([])
    counts = {}
    with open(filename, 'r') as f:
        lines = f.read().strip().split('\n')
    for line in lines:
        lineg = line.split('\t')
        if len(lineg) == 2 and len(line.strip()) != 0:
            label, nr = line.split('\t')
            if label != "Shared_by_1":
                counts[label] = int(nr)
                if "unique" in label:
                    names.add(label[:label.find("_unique")])
    return list(names), counts


def get_grays(nr):
    stepsize = round(256/nr)
    grays = []
    for i in range(nr):
        tmp = hex(stepsize*i).replace('0x','').zfill(2)
        grays.append(tmp*3)
    return grays


description = "reate Excel pie charts of pangemone counts data (part of Raka pangenome workflow)"
colors = ["66B032", "9BD770", "FC7307", "FEAB6D", "8601AF", "C91BFE", "347B98", "67AFCB", "CBCB01", "FEFE33", "A70F01", "FE2712", "0247FE", "678FFE"]
grays = ["444444", "666666", "888888", "aaaaaa", "cccccc", "eeeeee", "f0f0f0"]


# main program
if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=description, add_help=True,
                                     formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument('-i', dest='infile', help='name of input file', required=True)
    parser.add_argument('-o', dest='outfile', help='name of output file', required=True)

    options = vars(parser.parse_args())
    names, counts = read_counts(options['infile'])

    wb = Workbook()

    sheet = wb.create_sheet()
    sheet.title = "chart"

    sheet.append(["category", "number of OGs"])

    # add the numbers
    for species in names:
        label = f"{species}_unique_core"
        sheet.append([label, counts[label]])
        label = f"{species}_unique_pan"
        sheet.append([label, counts[label]])

    for i in range(1, len(names)):
        label = f"Shared_by_{i + 1}"
        sheet.append([label, counts[label]])

    nr_rows = len(counts) + 1
    # add the piechart
    pie = PieChart()
    labels = Reference(sheet, min_col=1, min_row=2, max_row=nr_rows)
    data = Reference(sheet, min_col=2, min_row=1, max_row=nr_rows)
    pie.add_data(data, titles_from_data=True)
    pie.set_categories(labels)
    pie.title = "number of OGs per category"

    # set the colors
    series = pie.series[0]
    for i in range(len(names*2)):
        pt = DataPoint(idx=i)
        pt.graphicalProperties.solidFill = colors[i]
        series.dPt.append(pt)

    grays = get_grays(len(counts) - len(names*2) + 1) 
    for i in range(len(names*2), len(counts)):
        pt = DataPoint(idx=i)
        pt.graphicalProperties.solidFill = grays[len(counts) - i]
        series.dPt.append(pt)

    sheet.add_chart(pie, "D1")

    empty_sheet = wb['Sheet']
    wb.remove(empty_sheet)
    wb.save(options['outfile'])
    sys.exit()
