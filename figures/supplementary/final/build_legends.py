"""Build one Word legend page per supplementary figure, with no figures.
Run: python scripts/build_legends.py scripts/legends.json OUTPUT.docx
Requires python-docx. Figure panels and citations are specified in legends.json.
"""
from pathlib import Path
import json,sys
from docx import Document
from docx.shared import Inches,Pt,RGBColor
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
legends=json.loads(Path(sys.argv[1]).read_text())
assert [x['number'] for x in legends]==list(range(1,15))
doc=Document();sec=doc.sections[0]
sec.page_width=Inches(8.5);sec.page_height=Inches(11)
sec.top_margin=sec.bottom_margin=Inches(.75)
sec.left_margin=sec.right_margin=Inches(.8)
style=doc.styles['Normal'];style.font.name='Arial';style.font.size=Pt(10.5);style.font.color.rgb=RGBColor(0,0,0)
style.paragraph_format.line_spacing=1.05
style.paragraph_format.space_after=Pt(6)
for name in ['Title','Heading 1','Heading 2']:
 st=doc.styles[name];st.font.name='Arial';st.font.color.rgb=RGBColor(0,0,0)
# Each legend starts on a new page; there is intentionally no cover page,
# embedded image, figure placeholder or explanatory review text.
for entry in legends:
 if entry['number']>1:doc.add_page_break()
 p=doc.add_paragraph();p.paragraph_format.space_after=Pt(5)
 r=p.add_run(f"Supplementary Figure {entry['number']}");r.bold=True;r.font.size=Pt(12)
 p=doc.add_paragraph();p.paragraph_format.space_after=Pt(10)
 r=p.add_run(entry['title']);r.bold=True;r.font.size=Pt(11)
 for tag,text in entry['paragraphs']:
  p=doc.add_paragraph()
  if tag:p.add_run(tag+', ').bold=True
  p.add_run(text)
# Plain page numbers aid assembly without adding a separate title/header.
p=sec.footer.paragraphs[0];p.alignment=1
field=OxmlElement('w:fldSimple');field.set(qn('w:instr'),'PAGE');p._p.append(field)
doc.core_properties.title='Supplementary figure legends'
doc.core_properties.subject='The architecture of plasma proteomic information about future disease'
doc.core_properties.author='Gaspard Kerner'
out=Path(sys.argv[2]);out.parent.mkdir(parents=True,exist_ok=True);doc.save(out)
print(f'Saved {len(legends)} legend pages: {out}')
