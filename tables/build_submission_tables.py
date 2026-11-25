#!/usr/bin/env python3
"""Build the four plain submission workbooks from generated numerical results.

This does not read an earlier Excel file or contain frozen numerical results.
Run the analysis/table collectors first. Missing inputs stop submission export.
"""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
from plain_workbook import write_workbook


def read_table(path, skip=0):
    delimiter = ',' if path.suffix == '.csv' else '\t'
    with path.open(encoding='utf-8-sig', newline='') as handle:
        for _ in range(skip):
            next(handle)
        rows = list(csv.reader(handle, delimiter=delimiter))
    # Only values below the header can become numbers; identifiers are preserved.
    text_columns = {'code', 'icd-10', 'disease', 'coding', 'indicator'}
    headers = rows[0]
    for row in rows[1:]:
        for i, value in enumerate(row):
            if value in ('NA', 'NaN', 'nan', 'Inf', '-Inf'):
                row[i] = None
            elif i < len(headers) and headers[i].lower() not in text_columns:
                try:
                    number = float(value)
                    if math.isfinite(number):
                        row[i] = number
                except ValueError:
                    pass
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('results', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--table2-numerical', type=Path)
    parser.add_argument('--only', choices=['Table_1','Supplementary_Table_1','Supplementary_Table_2','Supplementary_Table_3'])
    args = parser.parse_args()
    root = args.results.resolve(strict=True)
    if args.output.exists() and ((args.output/('ProteinDisease_'+args.only+'.xlsx')).exists() if args.only else list(args.output.glob('*.xlsx'))):
        parser.error('Choose a new output folder; previous workbooks are preserved.')
    numerical = args.table2_numerical or root / 'tables/supplementary/table2/numerical'
    with (numerical/'table_index.tsv').open() as handle:
        entries = list(csv.DictReader(handle, delimiter='\t'))
    missing = [x['sheet'] for x in entries if x['status'] != 'AVAILABLE']
    if missing:
        raise SystemExit('Submission export blocked by missing inputs: ' + ', '.join(missing))

    # Build all worksheet specifications before writing any workbook.
    table1 = [('Leading proteins', read_table(root/'tables/main/Table1.csv', skip=1))]
    cohort = json.loads((root/'tables/supplementary/cohort_details/worksheets.json').read_text())
    supplementary1 = [(name, [item['headers'], *item['rows']]) for name, item in cohort.items()]
    contents = [['Worksheet', 'Analysis', 'Figure', 'Rows', 'Calibration', 'Uncertainty']]
    contents.extend([[x['sheet'], x['analysis'], x['figure'], int(x['rows']),
                      x['calibration'], x['uncertainty']] for x in entries])
    supplementary2 = [('Contents', contents)] + [
        (x['sheet'], read_table(numerical/x['exported_file'])) for x in entries]
    comparison = root/'tables/supplementary/table3/numerical'
    supplementary3 = [('PDV comparison', read_table(comparison/'pdv_comparison.tsv')),
                      ('Across disease correlation', read_table(comparison/'comparison_summary.tsv'))]
    books = [
        ('Table_1', 'Table 1. Proteins consistently ranked first across five training folds', table1),
        ('Supplementary_Table_1', 'Supplementary Table 1. Participants, diseases, targeted medications and covariates', supplementary1),
        ('Supplementary_Table_2', 'Supplementary Table 2. Numerical results of main and secondary analyses', supplementary2),
        ('Supplementary_Table_3', 'Supplementary Table 3. Full-sample and held-out-fold PDV estimates', supplementary3)]
    if args.only:
        books = [book for book in books if book[0] == args.only]
    receipt = []
    for filename, title, sheets in books:
        path = args.output/('ProteinDisease_'+filename+'.xlsx')
        write_workbook(path, title, sheets)
        receipt.append(dict(file=path.name, worksheets=len(sheets),
                            sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
    (args.output/('table_export_receipt_'+args.only+'.json' if args.only else 'table_export_receipt.json')).write_text(json.dumps(receipt, indent=2))
    print(f'PASS: {len(books)} plain workbooks exported from generated numerical inputs.')


if __name__ == '__main__':
    main()
