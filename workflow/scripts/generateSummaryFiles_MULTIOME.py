#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
@author: Vicky

usage: python generateSummaryFiles_MULTIOME.py [workbook_name] [--samples SAMPLE ...]

"""


import argparse, glob, xlsxwriter, csv, os
from shutil import copyfile

metricsPath = 'finalreport/'
summaryPath = 'finalreport/summaries/'
def main(workbook_name='metric_summary', samples=None):
    if samples is None:
        samples = sorted(os.path.dirname(os.path.dirname(path))
                         for path in glob.glob('*/outs/summary.csv'))
    createMetricsSummary(samples, workbook_name)
    copyWebSummary(samples)

def is_number(s):
    try:
        float(s)
        if '_' in s:
            return False
        return True
    except ValueError:
        return False

def createMetricsSummary(samples, workbook_name):
    try:
        os.makedirs(metricsPath)
    except OSError:
        if not os.path.isdir(metricsPath):
            raise
    files = [os.path.join(sample, 'outs', 'summary.csv') for sample in samples]
    files.sort()

    workbook = xlsxwriter.Workbook(os.path.join(metricsPath, workbook_name + '.xlsx'))
    worksheet = workbook.add_worksheet("metrics_summary")
    worksheet.set_column(0, 12, 10.1)
    worksheet.set_column(13, 16, 12.2)
    worksheet.set_column(17,20, 10)

    formatNum = workbook.add_format({'num_format': '#,###'})
    formatDec = workbook.add_format({'num_format': '#.####'})
    formatPer = workbook.add_format({'num_format': '0.00%'})
    formatHead = workbook.add_format({'bold': True, 'italic': True, 'text_wrap': True, 'align': 'center'})

    row = 1
    for filename in files:
        with open(filename, 'r') as csvfile:
            f = csv.reader(csvfile, delimiter=',', quotechar='"')
            header = next(f)
            line = next(f)
            #worksheet.write(row, 0, filename.split('/')[0])
            col = 0
            for i in line:
                i = i.strip('"')

                if '%' in i:
                    worksheet.write(row, col, float(i.strip('%'))/100, formatPer)
                elif is_number(i):
                    if i.isdigit():
                        worksheet.write(row, col, int(i.replace(',','')), formatNum)
                    else:
                        worksheet.write(row, col, float(i.replace(',','')), formatDec)
                else:
                    worksheet.write(row, col, i)
                col += 1
            row += 1

    col = 0
    row = 0
    # worksheet.write(0, 0, "Sample", formatHead)
    for i in header:
        worksheet.write(row, col, i, formatHead)
        col += 1

    #for i in samples:
    #    worksheet = workbook.add_worksheet(i)

    workbook.close()

def copyWebSummary(samples):
    try:
        os.makedirs(summaryPath)
    except OSError:
        if not os.path.isdir(summaryPath):
            raise
    for sample in samples:
        copyfile(os.path.join(sample, 'outs', 'web_summary.html'),
                 os.path.join(summaryPath, sample + '_web_summary.html'))

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument('workbook_name', nargs='?', default='metric_summary')
    parser.add_argument('--samples', nargs='+')
    args = parser.parse_args()
    main(args.workbook_name, args.samples)
