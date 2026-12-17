from pathlib import Path
import csv
from docx import Document
from docx.shared import Pt, RGBColor
ROOT=Path(__file__).resolve().parents[2]
rows=list(csv.reader((ROOT/'Data/Site_information/Table_S1_definitions.csv').open()))
d=Document();d.styles['Normal'].font.name='Times New Roman';d.styles['Normal'].font.size=Pt(10)
for style_name in ['Normal','Title','Heading 1']:
    style=d.styles[style_name];style.font.name='Times New Roman';style.font.color.rgb=RGBColor(0,0,0)
    for fonts in style.element.xpath('.//w:rFonts'):
        for attr in list(fonts.attrib):
            if attr.endswith('Theme'):del fonts.attrib[attr]
    for border in list(style.element.xpath('.//w:pBdr')):border.getparent().remove(border)
d.styles['Title'].font.size=Pt(17)
d.add_heading('Table S1. Abbreviations and definitions',0)
t=d.add_table(rows=0,cols=3);t.style='Table Grid'
for row in rows:
 for cell,text in zip(t.add_row().cells,row):cell.text=text
out=ROOT/'Results/Tables/Publication';out.mkdir(parents=True,exist_ok=True);d.save(out/'Table_S1_abbreviations.docx')
