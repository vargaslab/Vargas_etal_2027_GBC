"""Build Supplementary Table S2 from existing Figure 4 and final Figure 5 CSVs."""
from pathlib import Path
from datetime import datetime
import csv
import hashlib
import json
import math

from docx import Document
from docx.shared import Inches, Pt, RGBColor
from docx.enum.table import WD_TABLE_ALIGNMENT, WD_CELL_VERTICAL_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn

ROOT = Path(__file__).resolve().parents[2]
QA = ROOT / 'Results/QA/table_s2'
QA.mkdir(parents=True,exist_ok=True)
OUT = ROOT / 'Results/Tables/Publication'
OUT.mkdir(parents=True, exist_ok=True)
SOURCES = {
    'WUE groups': ROOT / 'Results/Figure4/Figure4_WUE_strong_trend_representation_summary.csv',
    'WUE baselines': ROOT / 'Results/Figures_supplementary/Supplementary_Figure5_WUE_CGS_pixel_networks_above_shuttle_median_summary.csv',
    'Climate groups and baselines': ROOT / 'Results/Figure4/Figure4_sigma_climate_departure_representation_summary.csv',
}
read_csv = lambda p: list(csv.DictReader(p.open()))
wue, baseline, climate = (read_csv(p) for p in SOURCES.values())
NETWORKS = ['FLUXNET_2015', 'FLUXNET_Shuttle', 'FLUXNET_H']
GROUPS = ['All significant', 'Top 50%', 'Top 25%', 'Top 10%', 'Top 5%']
CLIMATE_GROUPS = ['All land', 'Top 50%', 'Top 25%', 'Top 10%', 'Top 5%']
records = []
assert len(wue) == 30 and len(climate) == 15
assert len({(r['network'], r['trend_class'], r['intensity_class']) for r in wue}) == 30
assert len({(r['network'], r['intensity_class']) for r in climate}) == 15

for direction in ['positive', 'negative', 'climate']:
    rows = climate if direction == 'climate' else [r for r in wue if r['trend_class'] == direction]
    groups = CLIMATE_GROUPS if direction == 'climate' else GROUPS
    for group in groups:
        for network in NETWORKS:
            row = next(r for r in rows if r['network'] == network and r['intensity_class'] == group)
            if direction == 'climate':
                b = float(next(r for r in climate if r['network'] == network and r['intensity_class'] == 'All land')['pct_area_above_threshold'])
            else:
                candidates = [r for r in baseline if r['network'] == network]
                assert len(candidates) == 2
                assert len({r['pct_all_land_above_threshold'] for r in candidates}) == 1
                b = float(candidates[0]['pct_all_land_above_threshold'])
                assert row['shuttle_median_CGS_threshold'] == candidates[0]['shuttle_median_CGS_threshold']
                if group == 'All significant':
                    other = next(r for r in candidates if r['trend_class'] == direction)
                    assert math.isclose(float(row['pct_area_above_threshold']), float(other['pct_area_above_threshold']), abs_tol=1e-10)
            overlap = float(row['pct_area_above_threshold'])
            lo, hi = float(row['ci_low']), float(row['ci_high'])
            assert 0 <= lo <= overlap <= hi <= 100 and 0 < b <= 100
            records.append(dict(analysis=direction, group=group, network=network,
                baseline_pct=b, overlap_pct=overlap, overlap_ci_low=lo, overlap_ci_high=hi,
                ratio=overlap / b, CGS_threshold=float(row['shuttle_median_CGS_threshold']),
                n_cells=int(row['n_cells']), area_m2=float(row['area_weight_sum'])))

assert len(records) == 45
assert all(r['ratio'] == 1 for r in records if r['analysis'] == 'climate' and r['group'] == 'All land')
doc = Document()
sec = doc.sections[0]
sec.page_width, sec.page_height = Inches(8.5), Inches(11)
sec.top_margin, sec.bottom_margin = Inches(0.65), Inches(0.65)
sec.left_margin, sec.right_margin = Inches(0.65), Inches(0.65)
for name in ['Normal', 'Title', 'Heading 1', 'Caption']:
    style = doc.styles[name]
    style.font.name = 'Times New Roman'
    style.font.color.rgb = RGBColor(0, 0, 0)
    style.font.size = Pt(11)
    style.paragraph_format.space_after = Pt(6)
    style.paragraph_format.line_spacing = 1.05
    # Remove template theme fonts and the built-in blue Title paragraph rule.
    for fonts in style.element.findall('.//' + qn('w:rFonts')):
        for key in list(fonts.attrib):
            if 'theme' in key.lower():
                del fonts.attrib[key]
    for border in style.element.findall('.//' + qn('w:pBdr')):
        border.getparent().remove(border)
doc.styles['Title'].font.size = Pt(13)
doc.styles['Title'].font.bold = True
doc.styles['Heading 1'].font.size = Pt(11)
doc.styles['Heading 1'].font.bold = True
doc.core_properties.title = 'Supplementary Table S2 Coverage gaps WUE trends and climate departure'
doc.core_properties.author = 'Rodrigo Vargas'
doc.core_properties.subject = 'Overlap percentages and land-area baselines from the existing analyses'

def paragraph(text, bold_lead=None, size=10.5):
    p = doc.add_paragraph()
    if bold_lead:
        p.add_run(bold_lead).bold = True
        p.add_run(text)
    else:
        p.add_run(text)
    for run in p.runs:
        run.font.size = Pt(size)
    return p

def cell_format(cell, text, header=False, shade=None, left=False):
    cell.text = text
    cell.vertical_alignment = WD_CELL_VERTICAL_ALIGNMENT.CENTER
    p = cell.paragraphs[0]
    p.alignment = WD_ALIGN_PARAGRAPH.LEFT if left else WD_ALIGN_PARAGRAPH.CENTER
    p.paragraph_format.space_before = Pt(0)
    p.paragraph_format.space_after = Pt(0)
    p.paragraph_format.line_spacing = 1.0
    p.paragraph_format.keep_with_next = False
    for run in p.runs:
        run.font.name = 'Times New Roman'
        run.font.size = Pt(10)
        run.bold = header
        run.font.color.rgb = RGBColor(0, 0, 0)
    tcpr = cell._tc.get_or_add_tcPr()
    margins = OxmlElement('w:tcMar')
    for side, value in [('top', 70), ('bottom', 70), ('left', 80), ('right', 80)]:
        el = OxmlElement('w:' + side)
        el.set(qn('w:w'), str(value))
        el.set(qn('w:type'), 'dxa')
        margins.append(el)
    tcpr.append(margins)
    borders = OxmlElement('w:tcBorders')
    for side in ['top', 'left', 'bottom', 'right']:
        el = OxmlElement('w:' + side)
        for key, value in [('val', 'single'), ('sz', '4'), ('color', 'D9D9D9')]:
            el.set(qn('w:' + key), value)
        borders.append(el)
    tcpr.append(borders)
    if shade:
        shd = OxmlElement('w:shd')
        shd.set(qn('w:fill'), shade)
        tcpr.append(shd)

sections = [
    ('positive', 'A Positive WUE trends'),
    ('negative', 'B Negative WUE trends'),
    ('climate', 'C Climate departure'),
]
headers = ['Intensity group', 'Site compilation', 'Land-area\nbaseline (%)', 'Overlap (%)\n[95% CI]', 'Overlap /\nbaseline']
widths = [1.05, 1.55, 1.15, 2.1, 1.15]
for index, (analysis, heading) in enumerate(sections):
    if index:
        doc.add_page_break()
    doc.add_paragraph('Supplementary Table S2' + (' continued' if index else ''), 'Title')
    if not index:
        paragraph('Overlap of coverage gaps with WUE trends and climate departure relative to the corresponding land-area baseline.', size=11)
        paragraph('Overlap is the percentage of each group with CGS at or above the common FLUXNET_Shuttle median threshold. The baseline is the percentage of all land in the corresponding analysis domain above the same threshold. The ratio is overlap divided by baseline.')
    doc.add_paragraph(heading, 'Heading 1')
    paragraph('CGS threshold = ' + ('0.1575 on the retained climate-analysis grid.' if analysis == 'climate' else '0.1440 on the native MODIS reference grid.'), size=10)
    table = doc.add_table(rows=1, cols=5)
    table.alignment = WD_TABLE_ALIGNMENT.CENTER
    table.autofit = False
    for col, width in zip(table.columns, widths):
        col.width = Inches(width)
    for cell, width, label in zip(table.rows[0].cells, widths, headers):
        cell.width = Inches(width)
        cell_format(cell, label, header=True, shade='E8EEF3')
    repeat = OxmlElement('w:tblHeader')
    table.rows[0]._tr.get_or_add_trPr().append(repeat)
    subset = [r for r in records if r['analysis'] == analysis]
    for i, r in enumerate(subset):
        cells = table.add_row().cells
        label = 'All significant' if r['group'] == 'All significant' else r['group']
        texts = [label, r['network'], f"{r['baseline_pct']:.1f}",
            f"{r['overlap_pct']:.1f} [{r['overlap_ci_low']:.1f}\u2013{r['overlap_ci_high']:.1f}]", f"{r['ratio']:.2f}"]
        for j, (cell, width, text) in enumerate(zip(cells, widths, texts)):
            cell.width = Inches(width)
            cell_format(cell, text, shade='F5F5F5' if (i // 3) % 2 else None, left=j < 2)
        nosplit = OxmlElement('w:cantSplit')
        table.rows[-1]._tr.get_or_add_trPr().append(nosplit)
    paragraph('', size=3)
    if analysis != 'climate':
        paragraph('WUE groups include slopes passing the pixel-wise, unadjusted p < 0.05 criterion, with at least 16 valid annual observations during 2000\u20132021. Top groups refer to the strongest absolute slopes within this trend direction. Percentages defining these groups are area-weighted.', bold_lead='Notes. ')
        if analysis == 'positive':
            paragraph('The historical inventory indicates potential coverage from known site locations, regardless of data accessibility. All displayed ratios were calculated from unrounded percentages.', size=10)
    else:
        paragraph('Top groups refer to the highest area-weighted climate-departure values within the retained domain. These are relative departure categories, not tests of statistically significant climatic novelty. The All land rows provide the baseline, so their ratios equal one by definition.', bold_lead='Notes. ')
        paragraph('For all sections, brackets report the 95% spatial block-resampling confidence intervals for overlap percentages. Ratios are descriptive point estimates; no confidence intervals or spatial permutation tests were calculated for them. Values above one indicate greater overlap than the land-area baseline; values below one indicate smaller overlap. WUE and climate calculations retain their respective domains and CGS thresholds. Rounding is applied only for display.')
doc.save(OUT / 'Table_S2_overlap_baselines.docx')
sources = {name: dict(path=str(p.relative_to(ROOT)), sha256=hashlib.sha256(p.read_bytes()).hexdigest()) for name, p in SOURCES.items()}
(QA / 'table_values_and_sources.json').write_text(json.dumps(dict(created=datetime.now().isoformat(), sources=sources, rows=records), indent=2) + '\n')
(QA / 'NUMERICAL_QA.json').write_text(json.dumps(dict(status='PASS', rows=len(records), sections=3,
    rows_per_section=15, source_estimates_unchanged=True, ratios_calculated_before_rounding=True,
    ratio_intervals_not_inferred=True, WUE_baseline_joins_verified=True,
    climate_baselines_from_same_final_domain=True), indent=2) + '\n')
print(OUT / 'Table_S2_overlap_baselines.docx')
