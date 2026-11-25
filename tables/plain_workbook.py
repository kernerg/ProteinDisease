"""Write plain Excel tables using Python's standard library.

Cells are stored as numbers or literal text; strings never become formulas.
No external spreadsheet service or local working directory is required.
"""
from pathlib import Path
import re
from xml.etree.ElementTree import Element, SubElement, tostring
from zipfile import ZipFile, ZIP_DEFLATED

NS = 'http://schemas.openxmlformats.org/spreadsheetml/2006/main'
REL = 'http://schemas.openxmlformats.org/officeDocument/2006/relationships'


def column_name(index):
    name = ''
    while index:
        index, remainder = divmod(index - 1, 26)
        name = chr(65 + remainder) + name
    return name


def write_workbook(path, title, sheets):
    """Each sheet is (name, rows); put the table title in A1 of the first sheet."""
    path = Path(path)
    if not sheets:
        raise ValueError('No worksheets supplied')
    names = [name for name, _ in sheets]
    if len(set(names)) != len(names):
        raise ValueError('Duplicate worksheet names')
    for name in names:
        if not name or len(name) > 31 or re.search(r'[\[\]:*?/\\]', name):
            raise ValueError('Invalid worksheet name: ' + name)
    book = Element('workbook', xmlns=NS, attrib={'xmlns:r': REL})
    sheet_list = SubElement(book, 'sheets')
    links = Element('Relationships', xmlns='http://schemas.openxmlformats.org/package/2006/relationships')
    types = Element('Types', xmlns='http://schemas.openxmlformats.org/package/2006/content-types')
    SubElement(types, 'Default', Extension='rels', ContentType='application/vnd.openxmlformats-package.relationships+xml')
    SubElement(types, 'Default', Extension='xml', ContentType='application/xml')
    SubElement(types, 'Override', PartName='/xl/workbook.xml', ContentType='application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml')
    path.parent.mkdir(parents=True, exist_ok=True)
    with ZipFile(path, 'w', ZIP_DEFLATED) as archive:
        for number, (name, values) in enumerate(sheets, 1):
            rows = ([[title], []] if number == 1 else []) + list(values)
            if len(rows) > 1048576:
                raise ValueError('Excel row limit exceeded: ' + name)
            sheet = Element('worksheet', xmlns=NS)
            data = SubElement(sheet, 'sheetData')
            for row_number, values in enumerate(rows, 1):
                row = SubElement(data, 'row', r=str(row_number))
                for col, value in enumerate(values, 1):
                    if value is None or value == '':
                        continue
                    cell = SubElement(row, 'c', r=f'{column_name(col)}{row_number}')
                    if isinstance(value, (int, float)) and not isinstance(value, bool):
                        if not __import__('math').isfinite(value):
                            raise ValueError('Nonfinite numeric value; represent unavailable values as blanks')
                        SubElement(cell, 'v').text = str(value)
                    else:
                        cell.set('t', 'inlineStr')
                        SubElement(SubElement(cell, 'is'), 't').text = str(value)
            SubElement(sheet_list, 'sheet', name=name, sheetId=str(number), attrib={f'{{{REL}}}id': f'rId{number}'})
            SubElement(links, 'Relationship', Id=f'rId{number}', Type=REL+'/worksheet', Target=f'worksheets/sheet{number}.xml')
            SubElement(types, 'Override', PartName=f'/xl/worksheets/sheet{number}.xml', ContentType='application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml')
            archive.writestr(f'xl/worksheets/sheet{number}.xml', tostring(sheet))
        archive.writestr('xl/workbook.xml', tostring(book))
        archive.writestr('xl/_rels/workbook.xml.rels', tostring(links))
        archive.writestr('[Content_Types].xml', tostring(types))
        root = Element('Relationships', xmlns='http://schemas.openxmlformats.org/package/2006/relationships')
        SubElement(root, 'Relationship', Id='rId1', Type=REL+'/officeDocument', Target='xl/workbook.xml')
        archive.writestr('_rels/.rels', tostring(root))
