from pathlib import Path
import csv
from docx import Document
from docx.shared import Inches,Pt,RGBColor
ROOT=Path(__file__).resolve().parents[2]
source = ROOT / 'Results/Sensitivity/WUE_FDR_ET_20261118/FDR_CGS_overlap_comparison.csv'
with source.open() as stream:
    rows = list(csv.DictReader(stream))
index = {(r['criterion'],r['network'],r['trend_class'],r['intensity_class']):r for r in rows}
assert len(index) == len(rows), 'Duplicate FDR comparison keys'
output = []
for label, sign, group in [('All positive','positive','All significant'),
                           ('All negative','negative','All significant'),
                           ('Strongest 5% positive','positive','Top 5%'),
                           ('Strongest 5% negative','negative','Top 5%')]:
    for network in ['FLUXNET_2015','FLUXNET_Shuttle','FLUXNET_H']:
        u = index['Unadjusted_p005',network,sign,group]
        b = index['BH_q005',network,sign,group]
        assert u['land_baseline_pct'] == b['land_baseline_pct']
        output.append(dict(group=label,network=network,land_baseline_pct=u['land_baseline_pct'],
                           pointwise_overlap_pct=u['overlap_pct'],BH_overlap_pct=b['overlap_pct'],
                           pointwise_overlap_to_baseline=u['overlap_to_baseline'],
                           BH_overlap_to_baseline=b['overlap_to_baseline']))
target = ROOT / 'Results/Tables/Publication/Table_S3_FDR_comparison.csv'
target.parent.mkdir(parents=True,exist_ok=True)
with target.open('w', newline='') as stream:
    writer = csv.DictWriter(stream,fieldnames=list(output[0]));writer.writeheader();writer.writerows(output)
print('Exported 12 paired comparisons:', target)

rows=list(csv.DictReader((ROOT/'Results/Tables/Publication/Table_S3_FDR_comparison.csv').open()))
d=Document();s=d.sections[0];s.page_width=Inches(11);s.page_height=Inches(8.5)
s.left_margin=s.right_margin=Inches(.65)
d.styles['Normal'].font.name='Times New Roman';d.styles['Normal'].font.size=Pt(10)
for style_name in ['Normal','Title','Heading 1']:
    style=d.styles[style_name];style.font.name='Times New Roman';style.font.color.rgb=RGBColor(0,0,0)
    for fonts in style.element.xpath('.//w:rFonts'):
        for attr in list(fonts.attrib):
            if attr.endswith('Theme'):del fonts.attrib[attr]
    for border in list(style.element.xpath('.//w:pBdr')):border.getparent().remove(border)
d.styles['Title'].font.size=Pt(17)
d.add_heading('Table S3. Sensitivity of coverage-gap overlap to FDR filtering',0)
t=d.add_table(rows=0,cols=7);t.style='Table Grid'
headers=['Trend group','Site set','Baseline (%)','Pointwise overlap (%)','BH overlap (%)','Pointwise ratio','BH ratio']
for c,v in zip(t.add_row().cells,headers):c.text=v
for r in rows:
 vals=[r['group'],r['network']]+[f'{float(r[k]):.1f}' for k in ['land_baseline_pct','pointwise_overlap_pct','BH_overlap_pct']]+[f'{float(r[k]):.2f}' for k in ['pointwise_overlap_to_baseline','BH_overlap_to_baseline']]
 for c,v in zip(t.add_row().cells,vals):c.text=v
d.add_paragraph('Pointwise OLS p < 0.05 versus Benjamini–Hochberg q < 0.05. Overlap uses native cell-area weights and the common Shuttle median CGS threshold. Strongest 5% groups are ranked separately within each sign and selection. Ratios are calculated before rounding; these are descriptive comparisons.')
d.save(ROOT/'Results/Tables/Publication/Table_S3_FDR_comparison.docx')
