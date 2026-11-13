#!/usr/bin/env python3
"""Package the completed simple-model figures and calculated Welch tests only."""
from pathlib import Path
import csv
import hashlib
import importlib.util
import io
import json
import math

from PIL import Image as PILImage
from pypdf import PdfReader, PdfWriter
from reportlab.lib import colors
from reportlab.pdfgen import canvas
from reportlab.platypus import Image, Spacer, PageBreak

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / 'output/h1_immune_subtypes_simple_20261105'
STAT = OUT / 'statistics'
TMP = ROOT / 'tmp/pdfs/immune_subtype_simple_20261105'
FINAL = ROOT / 'output/pdf/Immune_subtypes_simple_model_20261105.pdf'
spec = importlib.util.spec_from_file_location('package_style', ROOT / 'scripts/research/h1_immune_subtype_package_20261105.py')
style = importlib.util.module_from_spec(spec)
spec.loader.exec_module(style)
p, table, document = style.p, style.table, style.document

ENDPOINTS = [
    ('simple_beta_density_slope', 'Regression slopes in islets containing β cells'),
    ('immune_localization_fraction', 'Core fractions in islets without β cells'),
    ('immune_density_core_mm2', 'Core densities in islets without β cells'),
]


def readcsv(path):
    with path.open(newline='') as handle:
        return list(csv.DictReader(handle))


def number(value):
    x = float(value)
    assert math.isfinite(x)
    return f'{x:.5g}'


def image_flow(path, width, height):
    with PILImage.open(path) as im:
        iw, ih = im.size
    scale = min(width / iw, height / ih)
    return Image(str(path), width=iw * scale, height=ih * scale)


def methods():
    legends = json.loads((OUT / 'figure_legends.json').read_text())
    story = [p('Measurements and statistical methods', 'title'),
             p('Figure 1. Complete dataset overview', 'heading'),
             p('The inventory describes all accepted tissue cells and endocrine objects before hypothesis-specific islet eligibility. Donor bars show broad cell-type proportions among all retained tissue cells; disease bars are equal-donor means of those proportions. Endocrine and immune subtypes are combined within their accepted source groups. Endothelial combines blood-vessel and lymphatic endothelial cells. Unclassified includes unresolved and conflicting assignments. Each bar sums to 100%; the display aggregation does not retype or exclude cells.')]
    for title, body in legends:
        story += [p(title, 'heading'), p(body)]
    story += [p('Method references', 'heading'),
              p('Simple linear regression appears in the supplied ProtocolForRapid5Plex paper (PDF page 26, Figure 9L) and Heide paper (PDF page 23). Welch two-tailed t-tests appear in Seay et al., Tissue distribution and clonal diversity of the T and B cell repertoire in type 1 diabetes (PDF page 17). These references establish the component methods; the existing donor-level comparison framework is retained.', 'small'),
              p('Implementation documentation: R stats::lm (https://stat.ethz.ch/R-manual/R-devel/library/stats/html/lm.html), stats::t.test and stats::oneway.test. Source data are the accepted November 2 component-app release, matched to the November 4 production receipt. All 20 local cell-table hashes were rechecked for this repeat.', 'small')]
    dest = TMP / 'methods.pdf'
    document(dest, story, size=(792, 1008))
    return dest


def examples(manifest):
    paths = manifest.get('example_images', [])
    if not paths:
        return None
    story = [p('Islet regions and cell measurements', 'title'),
             p('Core: the islet outline. Peri: the 0–20 µm band outside that outline. Surrounding tissue: 20–100 µm outside the outline, clipped to tissue and excluding other endocrine cores and peri regions. The surrounding band is not a separately segmented exocrine compartment.')]
    for i, item in enumerate(paths):
        path = Path(item['path'] if isinstance(item, dict) else item)
        story += [image_flow(path, 720, 405), Spacer(1, 8)]
    story += [p('Existing CODEX examples: T1D donor 6533, Islet 63 with β cells and Islet 46 without β cells. DAPI blue, CHGA green, CD45 red. Core yellow, peri cyan, surrounding lilac; accepted immune cells have white rings and β cells green rings. Scale bars: 50 µm. These images illustrate the measurement regions and use all-immune cell overlays.', 'small')]
    dest = TMP / 'examples.pdf'
    document(dest, story, size=(792, 1100))
    return dest


def figure_page(record, index):
    path = Path(record['path'])
    with PILImage.open(path) as im:
        iw, ih = im.size
    w = 972
    display_h = 900 * ih / iw
    h = max(650, display_h + 215)
    dest = TMP / f'figure_{index:02d}.pdf'
    story = [p(record['title'], 'title'), image_flow(path, 900, display_h), Spacer(1, 8),
             p('Points are donor values; black diamonds and bars are means and 95% confidence intervals. Disease comparisons use Welch tests. Asterisks use the multiplicity-adjusted p values supplied in the statistical tables: * p < 0.05, ** p < 0.01, *** p < 0.001. All calculated comparisons are retained irrespective of significance. Each panel uses its own y-axis range.', 'small')]
    document(dest, story, size=(w, h))
    assert len(PdfReader(dest).pages) == 1
    return dest


def statistics_pages():
    omnibus = readcsv(STAT / 'welch_omnibus.csv')
    pairs = readcsv(STAT / 'welch_pairwise.csv')
    for row in omnibus + pairs:
        assert row['status'] == 'estimated'
        assert math.isfinite(float(row['p_value']))
        assert math.isfinite(float(row['p_for_figure']))
    story = [p('Calculated disease comparisons', 'title'),
             p('Welch ANOVA and two-sided Welch t-tests. The tables contain calculated comparisons only, including nonsignificant results. Raw p values and the adjusted p values used for figure symbols are shown. The accompanying HTML also includes the calculated Kruskal–Wallis and Wilcoxon results.', 'small'),
             p('BH correction uses the same planned families: 17 subtype overall tests or 51 subtype disease pairs per endpoint and test. All-immune and pooled-macrophage references use unadjusted overall p values and separate three-pair BH correction.', 'small')]
    for index, (endpoint, title) in enumerate(ENDPOINTS):
        if index:
            story.append(PageBreak())
        story += [p(title, 'heading')]
        om = [r for r in omnibus if r['endpoint'] == endpoint]
        pair = [r for r in pairs if r['endpoint'] == endpoint]
        if om:
            rows = [[r['subtype_label'], r['n_donors'], number(r['statistic']),
                     number(r['df_num']) + ', ' + number(r['df_den']),
                     number(r['p_value']), number(r['p_for_figure'])] for r in om]
            story += [p('Three-group comparison', 'heading'),
                      table(['Subtype', 'Donors', 'F', 'df1, df2', 'Raw p', 'Figure p'], rows,
                            [300, 65, 100, 135, 150, 150]), Spacer(1, 12)]
        if pair:
            scale = 100 if endpoint == 'immune_localization_fraction' else 1
            unit = 'percentage points' if scale == 100 else 'cells/mm²' if endpoint == 'immune_density_core_mm2' else 'standardized slope'
            rows = []
            for r in pair:
                effect = number(float(r['mean_difference']) * scale)
                ci = number(float(r['lower']) * scale) + ', ' + number(float(r['upper']) * scale)
                rows.append([r['subtype_label'], r['comparison'], r['n_1'] + ', ' + r['n_2'],
                             number(r['statistic']), number(r['df']), effect + '\n(' + ci + ')',
                             number(r['p_value']), number(r['p_for_figure'])])
            story += [p('Pairwise comparisons', 'heading'),
                      p('Mean difference is the first disease group minus the second, in ' + unit + '.', 'small'),
                      table(['Subtype', 'Comparison', 'Donors', 't', 'df', 'Mean difference\n(95% CI)', 'Raw p', 'Figure p'], rows,
                            [190, 105, 65, 80, 80, 200, 90, 90])]
    dest = TMP / 'statistics.pdf'
    document(dest, story, size=(972, 936))
    return dest, len(omnibus), len(pairs)


def main():
    TMP.mkdir(parents=True, exist_ok=True)
    manifest = json.loads((OUT / 'figure_manifest.json').read_text())
    figures = manifest['summary_figures']
    assert figures
    parts = [(methods(), 'Measurements and methods')]
    example = examples(manifest)
    if example:
        parts.append((example, 'Image examples and regions'))
    for i, record in enumerate(figures, 2):
        parts.append((figure_page(record, i), record['title']))
    stat_file, n_omnibus, n_pairs = statistics_pages()
    parts.append((stat_file, 'Calculated statistical comparisons'))
    writer = PdfWriter()
    writer.add_page(style.dataset_page())
    bookmarks = [('Figure 1 - Complete dataset', 0)]
    for path, title in parts:
        bookmarks.append((title, len(writer.pages)))
        writer.append(str(path), import_outline=False)
    total = len(writer.pages)
    for i, page in enumerate(writer.pages):
        w, h = float(page.mediabox.width), float(page.mediabox.height)
        buf = io.BytesIO()
        c = canvas.Canvas(buf, pagesize=(w, h))
        c.setFont('DVS', 8)
        c.setFillColor(colors.HexColor('#65707b'))
        c.drawString(22, 12, 'Immune subtype analysis: simple regression | 5 November 2026')
        c.drawRightString(w - 22, 12, f'{i + 1} / {total}')
        c.save()
        page.merge_page(PdfReader(buf).pages[0])
    for title, index in bookmarks:
        writer.add_outline_item(title, index)
    writer.add_metadata({'/Title': 'Immune subtype analysis: simple regression', '/Author': '',
                         '/Subject': 'Calculated comparisons, plots and statistics without biological interpretation'})
    with FINAL.open('wb') as handle:
        writer.write(handle)
    final_pages = PdfReader(FINAL).pages
    text = '\n'.join(page.extract_text() or '' for page in final_pages)
    assert '3,199,606' in text
    for token in ['not estimable', 'Rank-deficient', 'NE denotes']:
        assert token not in text
    validation = dict(status='passed', pdf_pages=len(final_pages), summary_figures=len(figures),
                      welch_overall_tests=n_omnibus, welch_pairwise_tests=n_pairs,
                      dataset_first=True, interpretation_added=False, prism_exports=0,
                      pdf_sha256=hashlib.sha256(FINAL.read_bytes()).hexdigest(),
                      bookmarks=[dict(title=t, page_1based=i + 1) for t, i in bookmarks])
    (OUT / 'pdf_package_validation.json').write_text(json.dumps(validation, indent=2) + '\n')
    print(json.dumps(validation, indent=2))


if __name__ == '__main__':
    main()
