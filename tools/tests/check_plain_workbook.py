#!/usr/bin/env python3
"""Validate literal strings, numeric precision and blank cells in plain XLSX export."""
import sys,tempfile
from pathlib import Path
from zipfile import ZipFile
from xml.etree import ElementTree as ET
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'tables'))
from plain_workbook import write_workbook
with tempfile.TemporaryDirectory() as directory:
    output=Path(directory)/'check.xlsx'
    write_workbook(output,'Table 1. Test',[('Data',[['code','estimate','missing','label'],
        ['001',0.219412238,None,'=literal text']])])
    with ZipFile(output) as archive:
        root=ET.fromstring(archive.read('xl/worksheets/sheet1.xml'))
    ns={'s':'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}
    cells={x.attrib['r']:x for x in root.findall('.//s:c',ns)}
    assert cells['A1'].find('s:is/s:t',ns).text=='Table 1. Test'
    assert cells['A4'].find('s:is/s:t',ns).text=='001'
    assert float(cells['B4'].find('s:v',ns).text)==0.219412238
    assert 'C4' not in cells
    assert cells['D4'].attrib['t']=='inlineStr' and root.find('.//s:f',ns) is None
print('PASS: workbook title, numeric precision, identifiers, blanks and literal strings.')
