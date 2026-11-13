#!/usr/bin/env python3
"""Package the subtype analysis figures, coverage and supplied Welch results.

Only presentation is performed here. No measurements, models or tests are
recalculated. The PDF operation marker must be run once before first execution.
"""
from pathlib import Path
import csv
import hashlib
import html
import io
import json

from PIL import Image as PILImage
from pypdf import PdfReader, PdfWriter, Transformation
from pypdf._page import PageObject
from reportlab.lib import colors
from reportlab.lib.styles import ParagraphStyle
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas
from reportlab.platypus import Image, KeepTogether, Paragraph, SimpleDocTemplate, Spacer, Table, TableStyle

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / 'output/h1_immune_subtypes_20261105'
DATA = OUT / 'data'
STATS = OUT / 'statistics'
FIGURES = OUT / 'figures'
TMP = ROOT / 'tmp/pdfs/immune_subtype_package_20261105'
FINAL = ROOT / 'output/pdf/Immune_subtype_islet_analysis_20261105.pdf'
DATASET_VECTOR = ROOT / 'tmp/pdfs/h1_package_20261105/figure1_vector.pdf'
GROUPS = ['ND', 'Aab+', 'T1D']
PAIRS = [('ND', 'Aab+'), ('ND', 'T1D'), ('Aab+', 'T1D')]
ENDPOINTS = [('adjusted_beta_density_slope', 'Adjusted association in beta-containing islets'),
             ('immune_localization_fraction', 'Core immune fraction in beta-absent islets'),
             ('immune_density_core_mm2', 'Core immune density in beta-absent islets')]
FIGURE_SPECS = [
    ('broad_association_full.png', 'Immune categories: adjusted associations', 'association'),
    ('broad_association_detail.png', 'Immune categories: enlarged ND and Aab+ comparisons', 'association_detail'),
    ('macrophage_association_full.png', 'Macrophage profiles: adjusted associations', 'association'),
    ('macrophage_association_detail.png', 'Macrophage profiles: enlarged ND and Aab+ comparisons', 'association_detail'),
    ('broad_beta_absent_fraction.png', 'Immune categories: core fractions in beta-absent islets', 'fraction'),
    ('broad_beta_absent_density.png', 'Immune categories: core densities in beta-absent islets', 'density'),
    ('macrophage_beta_absent_fraction.png', 'Macrophage profiles: core fractions in beta-absent islets', 'fraction'),
    ('macrophage_beta_absent_density.png', 'Macrophage profiles: core densities in beta-absent islets', 'density'),
]


def readcsv(path):
    with Path(path).open(newline='') as f:
        return list(csv.DictReader(f))


def sha(path):
    with Path(path).open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def plain(text):
    return str(text).replace('\u2011', '-').replace('\u2013', '-').replace('\u2014', '-').replace('\u2212', '-')


def init_styles():
    fonts = Path('/usr/share/fonts/truetype/dejavu')
    for name, file in [('DVS', 'DejaVuSans.ttf'), ('DVS-Bold', 'DejaVuSans-Bold.ttf')]:
        pdfmetrics.registerFont(TTFont(name, str(fonts / file)))
    pdfmetrics.registerFontFamily('DVS', normal='DVS', bold='DVS-Bold')
    return {
        'body': ParagraphStyle('body', fontName='DVS', fontSize=10.3, leading=14.5, spaceAfter=8),
        'small': ParagraphStyle('small', fontName='DVS', fontSize=8.7, leading=12, spaceAfter=6,
                                textColor=colors.HexColor('#4f5964')),
        'title': ParagraphStyle('title', fontName='DVS-Bold', fontSize=16, leading=20, spaceAfter=14),
        'heading': ParagraphStyle('heading', fontName='DVS-Bold', fontSize=11, leading=15,
                                  spaceBefore=6, spaceAfter=5),
        'table': ParagraphStyle('table', fontName='DVS', fontSize=8.5, leading=11),
        'tablehead': ParagraphStyle('tablehead', fontName='DVS-Bold', fontSize=8.5, leading=11),
    }


STYLES = init_styles()


def p(text, style='body'):
    return Paragraph(html.escape(plain(text)).replace('\n', '<br/>'), STYLES[style])


def document(path, story, size=(972, 828), margins=36):
    doc = SimpleDocTemplate(str(path), pagesize=size, leftMargin=margins, rightMargin=margins,
                            topMargin=36, bottomMargin=36,
                            title='Immune subtype islet analysis', author='')
    doc.build(story)


def table(headers, rows, widths):
    values = [[p(x, 'tablehead') for x in headers]]
    values += [[p(x, 'table') for x in row] for row in rows]
    t = Table(values, colWidths=widths, repeatRows=1, hAlign='LEFT')
    t.setStyle(TableStyle([
        ('VALIGN', (0, 0), (-1, -1), 'MIDDLE'),
        ('BACKGROUND', (0, 0), (-1, 0), colors.HexColor('#eaf0f3')),
        ('LINEBELOW', (0, 0), (-1, 0), .5, colors.HexColor('#bdc8d0')),
        ('ROWBACKGROUNDS', (0, 1), (-1, -1), [colors.white, colors.HexColor('#f5f7f9')]),
        ('TOPPADDING', (0, 0), (-1, -1), 5),
        ('BOTTOMPADDING', (0, 0), (-1, -1), 5),
    ]))
    return t


def label(mapping):
    name = mapping['subtype_label']
    if mapping['subtype_family'] == 'macrophage_profile':
        tokens = name.split()
        return ' '.join(tokens[:2]) + '\n' + ' '.join(tokens[2:])
    if mapping['subtype_id'] == 'macrophage_all':
        return 'Macrophage\n(all 12 profiles)'
    if mapping['subtype_id'] == 'hematopoietic_cd45_unsubtyped':
        return 'Hematopoietic CD45+\n(unsubtyped)'
    return name


def methods_page():
    sections = [
        ('Figure 1. Complete dataset',
         'The current app dataset contains 20 donors (7 ND, 7 Aab+, 6 T1D), 3,199,606 accepted unique tissue cells, '
         '288.83 mm² of tissue, 1,468 islets, 3,385 endocrine clusters and 5,227 endocrine singles. '
         'These inventory counts precede hypothesis-specific eligibility. Each donor bar contains all its tissue cells, '
         'counted once, including unclassified and conflicting assignments. Disease bars are equally weighted means of '
         'donor proportions. Bars show only broad types: Endocrine, Immune, Exocrine, Stromal, Endothelial, Neural '
         'and Unclassified. Endocrine and immune subtypes are pooled within their accepted source groups; blood-vessel '
         'and lymphatic endothelial cells are combined. Unclassified includes unresolved and conflicting assignments. '
         'The exact 44 source labels are retained in the companion dataset tables. ND means nondiabetic; Aab+ means autoantibody-positive; '
         'T1D means type 1 diabetes.'),
        ('Subtype measurements and analysis cohort',
         'The analysis reuses the existing 1,219 eligible physical islets: 866 containing at least one accepted beta cell '
         '(ND 438, Aab+ 386, T1D 42) and 353 containing none (ND 14, Aab+ 101, T1D 238). The 17 immune source labels '
         'comprise CD4 T cells, CD8a T cells, B cells, unsubtyped T cells, Hematopoietic CD45+ cells and 12 macrophage '
         'profiles. All immune cells and pooled macrophages are additional reference/aggregate analyses. Immune membership '
         'uses source identities before the display grouping used in Figure 1. No cell identities are reassigned.'),
        ('Regions, fractions and densities',
         'The core is the full islet polygon. Peri is the accepted 0-20 µm band. Surrounding tissue is the 20-100 µm '
         'annulus, clipped to tissue and excluding all Islet/Cluster cores and their 20 µm bands. Distances are measured '
         'from the islet boundary. For each subtype, core fraction = subtype core count / (subtype core + peri count). '
         'A zero denominator is undefined and is not assigned zero. Density = subtype count / the actual region area '
         'in mm²; observed zero counts give zero density. Original geometry, accepted core membership and acquisition-edge '
         'flags are retained. Surrounding tissue is not a separately segmented exocrine compartment.'),
        ('Beta-containing associations',
         'Within each subtype, islets with a defined core fraction enter the unchanged six-parameter donor model: '
         'beta-cell density as the response, subtype core fraction as the exposure, plus log(core area), '
         'log(peri/core area ratio), log(1 + nearby subtype count), and log(1 + surrounding subtype density). '
         'The response is standardized across those included islets; predictors are standardized within donor. '
         'Response scaling can differ across subtypes because their included islets differ. Disease comparisons are '
         'within subtype. Full model rank and positive residual degrees of freedom are required; no covariates are dropped.'),
        ('Beta-absent endpoints and disease comparisons',
         'For core fraction, each donor contributes the arithmetic mean of its defined per-islet fractions. '
         'For core density, all 353 beta-absent islets are retained, including zeros. Each available donor has equal '
         'weight. Black diamonds and error bars show group means and individual 95% t confidence intervals. '
         'Welch one-way ANOVA compares three disease states. Pairwise tests are two-sided Welch t-tests. '
         'A pairwise test can remain available when the third disease group is not estimable. Undefined tests are '
         'reported as not estimable. Kruskal-Wallis and Wilcoxon results are supplied in the full review tables.'),
        ('Multiple comparisons and symbols',
         'For the 17 mutually exclusive source subtypes, figure symbols use Benjamini-Hochberg (BH) adjustment across '
         '17 planned omnibus tests or 51 planned disease pairs, separately for each endpoint and test. Planned family '
         'sizes are retained when some tests are not estimable. The all-immune reference and pooled-macrophage aggregate '
         'use raw omnibus p values and BH adjustment across their three disease pairs. The exact figure p values '
         'are shown in the Welch tables. Symbols: * p < 0.05; ** p < 0.01; *** p < 0.001. '
         'Confidence intervals are not multiplicity-adjusted.'),
    ]
    # Share the finalized manuscript definitions with the HTML review.
    shared = json.loads((OUT / 'figure_legends.json').read_text())
    shared = [(heading, body.split(' The images below illustrate')[0]
               if heading == 'Regions and image examples' else body)
              for heading, body in shared]
    shared = [('Regions' if heading == 'Regions and image examples' else heading, body)
              for heading, body in shared]
    sections = [sections[0], *shared]
    story = [p('Dataset definitions and subtype methods', 'title')]
    for heading, body in sections:
        story += [p(heading, 'heading'), p(body)]
    story += [p('Source: uniform-20donor-20261102-component-app-v2, bound to the production receipt recorded '
                '4 November 2026. All 20 current cell-table hashes and the all-immune counts match the preceding '
                'analysis; the all-immune statistical results reproduce within numerical tolerance. '
                'No biological interpretation is added.', 'small')]
    dest = TMP / 'methods.pdf'
    document(dest, story, size=(972, 900))
    assert len(PdfReader(dest).pages) == 1
    return dest


def figure_page(filename, title, kind, number):
    path = FIGURES / filename
    width, height = PILImage.open(path).size
    img_w = 900
    img_h = img_w * height / width
    if kind.startswith('association'):
        caption = ('Each colored point is one estimable donor-specific adjusted slope in beta-containing islets. '
                   'Black diamonds and bars show equal-donor group means and individual 95% t confidence intervals. '
                   'Donor counts appear in each panel. An unavailable slope or test is not replaced with zero. ')
        if kind == 'association_detail':
            caption += ('These panels enlarge the same ND and Aab+ values; the preceding full-range figure retains '
                        'T1D and all observed values and interval limits. No refitting is performed for this display. ')
        else:
            caption += 'Each subtype panel retains the complete range of its donor values and group confidence intervals. '
    elif kind == 'fraction':
        caption = ('Each colored point is one donor mean of defined per-islet subtype core fractions in beta-absent '
                   'islets. The fraction is subtype core / (core + peri) count, displayed as a percentage. '
                   'Islets with no cells of that subtype in core plus peri have an undefined fraction. '
                   'Black diamonds and bars show equal-donor means and individual 95% t confidence intervals. ')
    else:
        caption = ('Each colored point is one donor mean of per-islet core subtype density in beta-absent islets. '
                   'All 353 eligible beta-absent islets are retained, including zero counts. Density is subtype core '
                   'count / whole core area in mm². Black diamonds and bars show equal-donor means and individual '
                   '95% t confidence intervals. Negative lower confidence limits are mathematical intervals, '
                   'not negative observed densities. ')
    caption += ('Asterisks use the figure p values and correction families defined in the methods and exact Welch tables. '
                'Blank or not-estimable comparisons have no significance symbol.')
    story = [p(f'Figure {number}. {title}', 'title'),
             Image(str(path), width=img_w, height=img_h), Spacer(1, 10), p(caption, 'small')]
    dest = TMP / f'figure_{number}.pdf'
    # Preserve the supplied figure's natural aspect ratio and comfortable
    # caption area instead of squeezing all figure layouts into one page size.
    document(dest, story, size=(972, max(650, img_h + 190)))
    assert len(PdfReader(dest).pages) == 1, filename
    return dest


def coverage_pages(mappings, counts):
    by_key = {(r['subtype_id'], r['endpoint'], r['donor_status']): r for r in counts}
    paths = []
    for endpoint, title in [('adjusted_beta_density_slope', 'Coverage: beta-containing associations'),
                            ('immune_localization_fraction', 'Coverage: beta-absent endpoints')]:
        rows = []
        if endpoint == 'adjusted_beta_density_slope':
            headers = ['Subtype'] + [x for g in GROUPS for x in [f'{g}\nIslets with\nsubtype', f'{g}\nModeled\nislets', f'{g}\nDonor\nslopes']]
            intro = ('The beta-containing source cohort has 438 ND, 386 Aab+ and 42 T1D islets. '
                     'Islets with subtype have at least one accepted cell of that subtype in core plus peri. '
                     'Modeled islets belong to donors with an estimable six-parameter adjusted model. '
                     'The last column for each disease state is the number of donor slopes entering its comparison.')
            for mapping in mappings:
                row = [label(mapping)]
                for group in GROUPS:
                    r = by_key[(mapping['subtype_id'], endpoint, group)]
                    row += [r['n_islets_available'], r['n_islets_analyzed'], r['n_donors_analyzed']]
                rows.append(row)
        else:
            headers = ['Subtype'] + [x for g in GROUPS for x in [f'{g}\nFraction\nislets', f'{g}\nFraction\ndonors', f'{g}\nDensity\ndonors']]
            intro = ('Core-fraction means use defined per-islet fractions, so their islet and donor counts vary '
                     'by subtype. Core-density means retain all eligible beta-absent islets, including zeros: '
                     '14 ND, 101 Aab+ and 238 T1D islets. Density donor counts remain 5 ND, 7 Aab+ and 6 T1D '
                     'for every subtype. Availability of donor values does not imply that a test with constant '
                     'values is estimable.')
            for mapping in mappings:
                row = [label(mapping)]
                for group in GROUPS:
                    r = by_key[(mapping['subtype_id'], endpoint, group)]
                    density = by_key[(mapping['subtype_id'], 'immune_density_core_mm2', group)]
                    row += [r['n_islets_analyzed'], r['n_donors_analyzed'], density['n_donors_analyzed']]
                rows.append(row)
        dest = TMP / f'coverage_{endpoint}.pdf'
        story = [p(title, 'title'), p(intro), table(headers, rows, [180] + [80]*9), Spacer(1, 10),
                 p('The first two aggregate/reference rows overlap the 17 mutually exclusive subtype rows. '
                   'Subtype tables are separate analyses and their denominators should not be summed across aggregate rows. '
                   'Complete donor availability, model status and reasons are supplied in the review data.', 'small')]
        document(dest, story, size=(972, 828))
        assert len(PdfReader(dest).pages) == 1
        paths.append(dest)
    return paths


def num(value, precision=4):
    if value == '' or value is None:
        return 'NE'
    return f'{float(value):.{precision}g}'


def welch_pages(mappings, omnibus, pairs):
    omap = {(r['subtype_id'], r['endpoint']): r for r in omnibus}
    pmap = {(r['subtype_id'], r['endpoint'], r['group_1'], r['group_2']): r for r in pairs}
    paths, exported = [], []
    for endpoint, title in ENDPOINTS:
        headers = ['Subtype', 'Omnibus\nF (df1, df2)', 'Omnibus\nraw p', 'Omnibus\nfigure p']
        headers += [x for a, b in PAIRS for x in [f'{a} vs {b}\nraw p', f'{a} vs {b}\nfigure p']]
        rows = []
        for mapping in mappings:
            om = omap[(mapping['subtype_id'], endpoint)]
            omnibus_stat = 'NE' if not om['statistic'] else (f"{float(om['statistic']):.4g}\n"
                              f"({float(om['df_num']):.4g}, {float(om['df_den']):.4g})")
            row = [label(mapping), omnibus_stat, num(om['p_value']), num(om['p_for_figure'])]
            record = dict(subtype_id=mapping['subtype_id'], endpoint=endpoint,
                          omnibus_p_raw=om['p_value'], omnibus_p_for_figure=om['p_for_figure'],
                          omnibus_status=om['status'], omnibus_reason=om['reason'])
            for a, b in PAIRS:
                r = pmap[(mapping['subtype_id'], endpoint, a, b)]
                row += [num(r['p_value']), num(r['p_for_figure'])]
                record[f'{a}_{b}_p_raw'] = r['p_value']
                record[f'{a}_{b}_p_for_figure'] = r['p_for_figure']
                record[f'{a}_{b}_status'] = r['status']
                record[f'{a}_{b}_reason'] = r['reason']
            rows.append(row)
            exported.append(record)
        dest = TMP / f'welch_{endpoint}.pdf'
        story = [p('Welch results: ' + title, 'title'),
                 p('Raw p values and the p values used for figure symbols are shown for every planned comparison. '
                   'NE denotes not estimable. A three-state test can be unavailable while a two-state comparison remains available.', 'small'),
                 table(headers, rows, [180, 100] + [77.5]*8), Spacer(1, 10),
                 p('Figure p: for the 17 source subtypes, BH adjustment uses 17 planned omnibus tests or 51 planned '
                   'pairs for this endpoint. All-immune and pooled-macrophage rows use raw omnibus p and BH across '
                   'three pairs. Raw and figure p values are displayed to four significant digits; full supplied '
                   'precision, pairwise t statistics, confidence intervals and explicit non-estimation reasons '
                   'are retained in the accompanying statistical tables. Group mean confidence intervals are '
                   'individual 95% t intervals.', 'small')]
        document(dest, story, size=(972, 864))
        assert len(PdfReader(dest).pages) == 1
        paths.append(dest)
    assert len(exported) == 57
    with (OUT / 'pdf_welch_table_audit.csv').open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=list(exported[0]))
        writer.writeheader(); writer.writerows(exported)
    return paths


def dataset_page():
    source = PdfReader(DATASET_VECTOR).pages[0]
    w, h = float(source.mediabox.width), float(source.mediabox.height)
    page = PageObject.create_blank_page(width=w, height=h+50)
    page.merge_transformed_page(source, Transformation().translate(tx=0, ty=24))
    buf = io.BytesIO(); c = canvas.Canvas(buf, pagesize=(w, h+50))
    c.setFont('DVS-Bold', 10); c.drawString(22, h+34, 'Figure 1. Complete dataset overview'); c.save()
    page.merge_page(PdfReader(buf).pages[0])
    return page


def main():
    expected = [FIGURES / file for file, _, _ in FIGURE_SPECS]
    missing = [str(p) for p in expected if not p.exists()]
    if missing:
        raise FileNotFoundError('Summary figures not yet ready: ' + ', '.join(missing))
    assert DATASET_VECTOR.exists()
    TMP.mkdir(parents=True, exist_ok=True); FINAL.parent.mkdir(parents=True, exist_ok=True)
    mappings = sorted(readcsv(DATA / 'subtype_mapping.csv'), key=lambda r: int(r['plot_order']))
    # Keep all-immune and aggregate macrophage references together before the
    # 17 mutually exclusive source labels, matching the table footnotes.
    mappings = [r for r in mappings if r['subtype_family'] in ['reference', 'macrophage_aggregate']] + [r for r in mappings if r['subtype_family'] not in ['reference', 'macrophage_aggregate']]
    counts = readcsv(STATS / 'counts.csv')
    omnibus = readcsv(STATS / 'welch_omnibus.csv')
    pairs = readcsv(STATS / 'welch_pairwise.csv')
    assert len(mappings) == 19 and len(omnibus) == 57 and len(pairs) == 171
    parts = [(methods_page(), 'Dataset definitions and subtype methods')]
    for number, (file, title, kind) in enumerate(FIGURE_SPECS, start=2):
        parts.append((figure_page(file, title, kind, number), 'Figure ' + str(number) + ' - ' + title))
    for path in coverage_pages(mappings, counts):
        parts.append((path, 'Analysis coverage - ' + path.stem.removeprefix('coverage_')))
    for path, (_, title) in zip(welch_pages(mappings, omnibus, pairs), ENDPOINTS):
        parts.append((path, 'Welch results - ' + title))
    writer = PdfWriter(); writer.add_page(dataset_page())
    bookmarks = [('Figure 1 - Complete dataset', 0)]
    for path, title in parts:
        bookmarks.append((title, len(writer.pages)))
        for page in PdfReader(path).pages:
            writer.add_page(page)
    n = len(writer.pages)
    assert n == 15
    for i, page in enumerate(writer.pages):
        w, h = float(page.mediabox.width), float(page.mediabox.height)
        buf = io.BytesIO(); c = canvas.Canvas(buf, pagesize=(w, h))
        c.setFont('DVS', 8); c.setFillColor(colors.HexColor('#65707b'))
        c.drawString(22, 12, 'Immune subtype islet analysis | 5 November 2026')
        c.drawRightString(w-22, 12, f'{i+1} / {n}'); c.save()
        page.merge_page(PdfReader(buf).pages[0])
    for title, index in bookmarks:
        writer.add_outline_item(title, index)
    writer.add_metadata({'/Title': 'Immune subtype islet analysis',
                         '/Subject': 'Current dataset, figures, coverage and statistical results without biological interpretation', '/Author': ''})
    with FINAL.open('wb') as f:
        writer.write(f)
    reopened = PdfReader(FINAL)
    texts = [page.extract_text() or '' for page in reopened.pages]
    assert '3,199,606' in texts[0]
    for text in texts[12:15]:
        assert 'All immune cells' in text and 'Hematopoietic CD45+' in text and 'LGALS3' in text
    validation = dict(status='passed', pdf_pages=len(reopened.pages), dataset_figure_first=True,
                      summary_figures=8, coverage_rows=38, welch_endpoint_rows=57,
                      planned_welch_tests=228, pdf_sha256=sha(FINAL),
                      source_table_hashes={str(p.relative_to(ROOT)): sha(p) for p in [STATS/'counts.csv', STATS/'welch_omnibus.csv', STATS/'welch_pairwise.csv', DATA/'subtype_mapping.csv']},
                      source_figure_hashes={str(p.relative_to(ROOT)): sha(p) for p in expected},
                      new_statistical_tests_in_packaging=0, prism_exports=0,
                      bookmarks=[dict(title=t, page_1based=i+1) for t, i in bookmarks])
    (OUT / 'pdf_package_validation.json').write_text(json.dumps(validation, indent=2)+'\n')
    print(json.dumps({k: v for k, v in validation.items() if k not in ['source_table_hashes', 'source_figure_hashes', 'bookmarks']}, indent=2))


if __name__ == '__main__':
    main()
