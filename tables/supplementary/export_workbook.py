#!/usr/bin/env python3
"""Write the checked numerical collection to a plain Excel workbook.

Usage: python3 export_workbook.py NUMERICAL_EXPORT OUTPUT.xlsx

Run collect_results.py first. Its index records unavailable analyses and
source checksums. This exporter retains that index as the first sheet and
writes only AVAILABLE inputs. It uses the Python standard library, with no
laboratory paths or spreadsheet service required. No formula is evaluated.
"""
import argparse
import csv
from pathlib import Path
import re
from xml.etree.ElementTree import Element, SubElement, tostring
from zipfile import ZipFile, ZIP_DEFLATED

NS = 'http://schemas.openxmlformats.org/spreadsheetml/2006/main'
REL = 'http://schemas.openxmlformats.org/officeDocument/2006/relationships'
NUMERIC = re.compile(r'-?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?\Z')
TEXT_KEYS = {'code', 'icd10', 'disease', 'method', 'model', 'metric', 'group', 'sheet'}


def column_name(number):
    """Excel uses letters rather than numbers to address columns."""
    result = ''
    while number:
        number, remainder = divmod(number - 1, 26)
        result = chr(65 + remainder) + result
    return result


def worksheet(rows, header_row):
    """Use inline text cells: strings can never become executable formulas."""
    document = Element('worksheet', xmlns=NS)
    views = SubElement(document, 'sheetViews')
    view = SubElement(views, 'sheetView', workbookViewId='0')
    SubElement(view, 'pane', ySplit=str(header_row), topLeftCell=f'A{header_row+1}',
               activePane='bottomLeft', state='frozen')
    columns = SubElement(document, 'cols')
    SubElement(columns, 'col', min='1', max=str(max(map(len, rows))), width='24', customWidth='1')
    data = SubElement(document, 'sheetData')
    headers = rows[header_row - 1]
    for number, values in enumerate(rows, 1):
        row = SubElement(data, 'row', r=str(number))
        for index, value in enumerate(values, 1):
            if value is None or value == '':
                continue
            value = str(value)
            key = headers[index - 1].lower() if index <= len(headers) else ''
            numeric = number > header_row and key not in TEXT_KEYS and NUMERIC.fullmatch(value)
            cell = SubElement(row, 'c', r=f'{column_name(index)}{number}')
            if numeric:
                SubElement(cell, 'v').text = value
            else:
                cell.set('t', 'inlineStr')
                SubElement(SubElement(cell, 'is'), 't').text = value
    return tostring(document, encoding='utf-8', xml_declaration=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('numerical_export', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--number', default='2')
    parser.add_argument('--title', default='Numerical results of main and secondary analyses')
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Choose a new output workbook; existing exports are preserved.')
    root = args.numerical_export.resolve(strict=True)
    with (root / 'table_index.tsv').open(newline='') as handle:
        reader = csv.DictReader(handle, delimiter='\t')
        keys = reader.fieldnames
        entries = list(reader)
    sheets = [('Contents', [
        ['Supplementary Table ' + args.number, args.title],
        ['Scope', 'Review collection; missing analyses remain listed in the index.'],
        ['Units', 'Source units retained; proportions are not multiplied by 100.'],
        ['Scales', 'PDV/adjusted prediction: residual; clinical-inclusive prediction: total liability.'],
        [], keys, *[[entry.get(key, '') for key in keys] for entry in entries]], 6)]
    for entry in entries:
        if entry['status'] != 'AVAILABLE':
            continue
        path = (root / entry['exported_file']).resolve()
        path.relative_to(root)
        with path.open(newline='') as handle:
            data = list(csv.reader(handle, delimiter='\t'))
        rows = [[entry['sheet']], ['Analysis', entry['analysis'], 'Figure', entry['figure']],
                ['Calibration', entry['calibration']], ['Uncertainty', entry['uncertainty']],
                ['Source', entry['result_path']], [], *data]
        if len(rows) > 1048576:
            raise ValueError('Excel row limit exceeded: ' + entry['sheet'])
        sheets.append((entry['sheet'], rows, 7))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    workbook = Element('workbook', xmlns=NS, attrib={'xmlns:r': REL})
    sheet_list = SubElement(workbook, 'sheets')
    relationships = Element('Relationships', xmlns='http://schemas.openxmlformats.org/package/2006/relationships')
    content = Element('Types', xmlns='http://schemas.openxmlformats.org/package/2006/content-types')
    SubElement(content, 'Default', Extension='rels', ContentType='application/vnd.openxmlformats-package.relationships+xml')
    SubElement(content, 'Default', Extension='xml', ContentType='application/xml')
    SubElement(content, 'Override', PartName='/xl/workbook.xml', ContentType='application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml')
    with ZipFile(args.output, 'w', ZIP_DEFLATED) as archive:
        for number, (name, rows, header) in enumerate(sheets, 1):
            if len(name) > 31 or re.search(r'[\[\]:*?/\\]', name):
                raise ValueError('Invalid Excel worksheet name: ' + name)
            SubElement(sheet_list, 'sheet', name=name, sheetId=str(number), attrib={f'{{{REL}}}id': f'rId{number}'})
            SubElement(relationships, 'Relationship', Id=f'rId{number}', Type=REL+'/worksheet', Target=f'worksheets/sheet{number}.xml')
            SubElement(content, 'Override', PartName=f'/xl/worksheets/sheet{number}.xml', ContentType='application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml')
            archive.writestr(f'xl/worksheets/sheet{number}.xml', worksheet(rows, header))
        archive.writestr('xl/workbook.xml', tostring(workbook))
        archive.writestr('xl/_rels/workbook.xml.rels', tostring(relationships))
        archive.writestr('[Content_Types].xml', tostring(content))
        root_relationship = Element('Relationships', xmlns='http://schemas.openxmlformats.org/package/2006/relationships')
        SubElement(root_relationship, 'Relationship', Id='rId1', Type=REL+'/officeDocument', Target='xl/workbook.xml')
        archive.writestr('_rels/.rels', tostring(root_relationship))
    print(f'Exported {len(sheets)} worksheets to {args.output}')


if __name__ == '__main__':
    main()
