"""Assemble current calculated results without changing scientific inputs or fits."""
from pathlib import Path
import csv
import hashlib
import html
import importlib.util
import io
import json
import math
import os
import re
import sys

from PIL import Image as PILImage
from pypdf import PdfReader, PdfWriter
from reportlab.lib import colors
from reportlab.pdfgen import canvas
from reportlab.platypus import Image, Spacer, PageBreak

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / 'output/remaining_hypotheses_20261105'
TMP = ROOT / 'tmp/pdfs/remaining_hypotheses_20261105'
FINAL = ROOT / 'output/pdf/Remaining_hypotheses_20261105.pdf'
GROUPS = ['h2_h4', 'h5', 'h6_h8', 'h9_h10']
TITLES = {
    'H2': 'Matrix coverage and immune localization',
    'H3': 'Vascular and lymphatic proximity',
    'H4': 'LGALS3-positive cell sources',
    'H5': 'Endocrine quantity and composition',
    'H6': 'Endocrine cell adjacency',
    'H7': 'Nerve–vessel proximity',
    'H8': 'Small β-bearing clusters and tissue fields',
    'H9': 'Aab+–T1D comparison at shared β quantity',
    'H10': 'Clinical C-peptide models',
}
DESCRIPTIONS = {
    'H2': 'Core immune density versus ColIV boundary coverage, conditioned on peri immune density; physical islets and endocrine clusters analyzed separately.',
    'H3': 'Immune density near vessel–endocrine boundary intersections versus reference tissue; lymphatic distance and peri immune density are a separate conditional comparison.',
    'H4': 'β-cell density versus the macrophage share of binary LGALS3-positive source cells, retaining positive-source density and nearby immune burden.',
    'H5': 'Donor percentages of objects containing β cells, endocrine cell fractions and densities, and occupancy of the saved composition states. This is the approved count-based replacement for the original INS-intensity endpoint.',
    'H6': 'β-cell density versus α/δ adjacency above the existing fixed-composition permutation reference, conditioned on β-cell fraction and nearby immune burden.',
    'H7': 'Log-transformed β-cell density versus observed INS-independent B3TUBB–vessel proximity, with nerve area, vessel area and immune burden retained.',
    'H8': 'Small β-bearing endocrine-cluster density in the full tissue tile census, including zero-object tiles, versus immune fields conditioned on the measured epithelial/stromal context.',
    'H9': 'Aab+–T1D difference in the H2 donor association after restricting to shared exposure and sampled β-cell quantity ranges; donor β-cell quantity remains in the comparison model.',
    'H10': 'Nested log-C-peptide models test addition of the fixed spatial score to sampled β-cell density, age and admission glucose. Donor-held-out errors, disease-conditioned models and the censored sensitivity are reported separately.',
}
spec = importlib.util.spec_from_file_location('report_style', ROOT / 'scripts/research/h1_immune_subtype_package_20261105.py')
style = importlib.util.module_from_spec(spec)
spec.loader.exec_module(style)
p, table, document = style.p, style.table, style.document


def readcsv(path):
    with Path(path).open(newline='') as f:
        return list(csv.DictReader(f))


def finite(x):
    try:
        return math.isfinite(float(x))
    except (ValueError, TypeError):
        return False


def num(x):
    return f'{float(x):.6g}' if finite(x) else ''


def pick(row, *keys):
    return next((row[k] for k in keys if row.get(k, '') not in ['', None, 'NA', 'nan']), '')


def rel(path):
    return os.path.relpath(Path(path), OUT)


def link(path, title):
    return '<a href="' + html.escape(rel(path), quote=True) + '">' + html.escape(title) + '</a>'


def load_figures():
    figures = []
    for group in GROUPS:
        records = json.loads((OUT / group / 'figure_manifest.json').read_text())
        for r in records:
            q = dict(r)
            # These donor/state percentages already appear in the H5 occupancy figures.
            if Path(q['path']).stem.endswith('_clinical_donor_states'):
                continue
            text = q.get('legend', '')
            if text.startswith('/') and len(text) < 500 and Path(text).is_file():
                text = Path(text).read_text()
            q['legend'] = text
            q['group'] = group
            assert Path(q['path']).is_file(), q['path']
            if 'svg' not in q and Path(q['path']).with_suffix('.svg').is_file():
                q['svg'] = str(Path(q['path']).with_suffix('.svg'))
            figures.append(q)
    # Technique examples precede their measurement and association panels.
    def priority(r):
        name = Path(r['path']).name
        if r['hypothesis'] == 'H8' and any(s in name for s in ['tissue_grid_examples', 'counted_tissue_images']):
            donor = next((i for i, case in enumerate(['112', '6090', '6520']) if '_' + case + '.' in name), 3)
            return (0, donor, int('counted_tissue_images' in name))
        if r['hypothesis'] == 'H9':
            for i, token in enumerate(['conditional_coverage', 'conditional_app_states', 'Aab_number', 'age_followup', 'specificity']):
                if token in name:
                    return (i + 1, 0, 0)
        return (0 if any(s in name for s in ['technique_examples', 'current_image', 'cell_graph_examples', 'tissue_grid_examples']) else 1, 0, 0)
    figures.sort(key=lambda r: (int(r['hypothesis'][1:]), priority(r)))
    assert len({r['path'] for r in figures}) == len(figures)
    return figures


def load_tests():
    sources = ['h2_h4/statistics/comparisons.csv', 'h2_h4/statistics/conditional_associations.csv',
               'h5/statistics/calculated_tests.csv', 'h6_h8/statistics/tests.csv', 'h9_h10/statistics/tests.csv']
    rows = []
    for source in sources:
        for r in readcsv(OUT / source):
            assert finite(r.get('p_value')), (source, r)
            assert 0 <= float(r['p_value']) <= 1
            q = dict(r)
            q['source'] = source
            q['measure'] = pick(r, 'endpoint_label', 'label', 'analysis', 'endpoint')
            if q['measure'] == 'beta_presence_percent':
                q['measure'] = 'Objects containing ≥1 β cell (%)'
            q['variant_display'] = pick(r, 'variant', 'analysis', 'endpoint')
            q['comparison_display'] = pick(r, 'comparison') or (pick(r, 'donor_status') + ' association versus zero')
            q['n_display'] = (str(r['n_1']) + ', ' + str(r['n_2'])) if finite(r.get('n_2')) and float(r['n_2']) > 0 else pick(r, 'n_donors')
            q['effect_display'] = num(pick(r, 'estimate', 'mean_difference'))
            if finite(r.get('lower')) and finite(r.get('upper')):
                q['effect_display'] += ' (' + num(r['lower']) + ', ' + num(r['upper']) + ')'
            # The sources use different names for Welch numerator/denominator df.
            df1 = pick(r, 'df_num', 'df1', 'df')
            df2 = pick(r, 'df_den', 'df2')
            q['df_display'] = num(df1) + (', ' + num(df2) if finite(df2) else '')
            if source.startswith('h9_h10/') and r['test'] in ['Donor linear-model coefficient', 'Welch t-test', 'Ordinary linear regression']:
                q['df_display'] = num(df2)
            q['adjusted'] = pick(r, 'p_BH', 'p_adjusted', 'p_bh_family')
            assert finite(q['adjusted']), (source, r)
            rows.append(q)
    return rows


def primary_inventory():
    rows = []
    h1 = next(r for r in readcsv(ROOT / 'output/h1_immune_subtypes_simple_20261105/statistics/welch_omnibus.csv')
              if r['subtype_id'] == 'all_immune' and r['endpoint'] == 'simple_beta_density_slope')
    rows.append(dict(hypothesis='H1', comparison='All-immune localization–β-density association in β-positive islets: disease comparison',
                     test=h1['test'], p_value=h1['p_value'], n_donors=h1['n_donors'], object_class='Islet', model='Previously completed simple model'))
    for group in GROUPS:
        rows.extend(readcsv(OUT / group / 'primary_comparisons.csv'))
    labels = {
        'H2': 'Disease comparison of ColIV coverage–core immune density slopes',
        'H3': 'Disease comparison of vessel-near minus reference immune density',
        'H4': 'Disease comparison of LGALS3 source share–β-density slopes',
        'H7': 'Disease comparison of nerve–vessel proximity–β-density slopes (20 µm)',
        'H8': 'Disease comparison of immune-field–small β-bearing cluster density slopes (200 µm grid)',
    }
    for row in rows:
        if row['hypothesis'] in labels:
            row['comparison'] = labels[row['hypothesis']]
    assert len({r['hypothesis'] for r in rows}) == len(rows)
    rows.sort(key=lambda r: int(r['hypothesis'][1:]))
    order = sorted(range(len(rows)), key=lambda i: float(rows[i]['p_value']))
    q = 1.0
    for rank in range(len(order), 0, -1):
        i = order[rank - 1]
        q = min(q, float(rows[i]['p_value']) * 10 / rank)
        rows[i]['p_BH_ten_planned'] = q
    dest = OUT / 'statistics/primary_inventory.csv'
    dest.parent.mkdir(exist_ok=True)
    with dest.open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)
    return rows


def htable(headers, rows):
    return '<div class="scroll"><table><thead><tr>' + ''.join('<th>' + html.escape(str(v)) + '</th>' for v in headers) + '</tr></thead><tbody>' + ''.join('<tr>' + ''.join('<td>' + html.escape(str(v)) + '</td>' for v in row) + '</tr>' for row in rows) + '</tbody></table></div>'


STAT_HEAD = ['Measurement / variant', 'Physical class', 'Comparison', 'Test', 'Donors', 'Statistic', 'df', 'Estimate (95% CI)', 'Raw p', 'Adjusted p', 'Family']


def stat_row(r):
    return [r['measure'] + ' / ' + r['variant_display'], r.get('object_class', ''), r['comparison_display'], r['test'],
            r['n_display'], num(r.get('statistic')), r['df_display'], r['effect_display'], num(r['p_value']), num(r['adjusted']), pick(r, 'family', 'adjustment_family')]


def is_main(r):
    if r['hypothesis'] == 'H9':
        return r.get('analysis') == 'shared_range'
    if r['hypothesis'] == 'H10':
        return r.get('analysis') in ['clinical', 'clinical_disease_conditioned', 'censored', 'censored_disease_conditioned']
    return r.get('family') in ['primary', 'H6_primary', 'H7_primary', 'H8_primary_200um'] and r['test'] in ['Welch ANOVA', 'Welch t-test', 'One-sample t-test', 'Paired t-test']


def audit_records():
    records = []
    for group in GROUPS:
        path = OUT / group / 'execution_audit.json'
        x = json.loads(path.read_text())
        records.append(dict(group=group, records=x))
    original = (ROOT / 'docs/T1D_research_hypotheses_20261022.md').read_text()
    conditions = {}
    for match in re.finditer(r'^### (H\d+) ([^\n]+)\n(.*?)(?=^### H\d+ |^## |\Z)', original, re.M | re.S):
        conditions[match.group(1)] = dict(title=match.group(2), original_conditions=re.findall(r'^\*\*(?:If |Same-data)[^\n]+', match.group(3), re.M))
    assert len(conditions) == 10
    assert all(len(x['original_conditions']) == 3 for x in conditions.values())
    audit = dict(original_plan=str(ROOT / 'docs/T1D_research_hypotheses_20261022.md'),
                 original_conditions=conditions, current_execution=records,
                 branch_judgment='Not assigned; no new biological interpretation or meaningful-effect threshold.')
    (OUT / 'execution_audit.json').write_text(json.dumps(audit, indent=2, ensure_ascii=False) + '\n')
    return records


INTRO = ('Current accepted dataset: 20 donors (7 ND, 7 Aab+, 6 T1D). The November 2 component-app release, bound to the November 4 production receipt, is reused; all 20 current local cell-table hashes and the saved app inputs match the accepted source. Physical islets and endocrine clusters are analyzed separately. Donors are the biological replicates. Actual image examples, measurement panels, disease comparisons, and saved app-state views are included.')
METHODS = ('The simplified donor regressions retain the exposure and the controls required by each question. Welch ANOVA compares three disease states; two-sided Welch t-tests compare disease pairs. Within-state conditional associations are reported separately. Planned Benjamini–Hochberg families and exact adjusted p values are retained in the tables; figure symbols use each figure’s declared family. Only calculated tests are presented, including nonsignificant tests. Confidence intervals are individual 95% intervals. Saved app UMAP coordinates, Leiden 0.5 identities and full-fit rank pseudotime are reused. Pseudotime is a profile ordering rather than elapsed disease time. The composition-state views do not supply a separate test of their defining features.')
SCOPE = ('The original if–then conditions and endpoint amendments are retained in the execution record. Follow-up execution is recorded factually; support or effect-exclusion branches are not assigned. Quantitative INS outcomes are superseded by the approved quantity/composition amendments. No Prism exports or biological interpretations are included.')


def reliability_review():
    path = OUT / 'audit/null_result_review/reliability_review.json'
    return json.loads(path.read_text()) if path.exists() else None


def review_rows(review, selected=None):
    rows = []
    for r in review['hypotheses']:
        if selected and r['hypothesis'] not in selected:
            continue
        evidence = (f"Primary n={r['primary_n_donors']}; raw p={num(r['primary_raw_p'])}; "
                    f"ten-test BH p={num(r['primary_ten_test_BH_p'])}. "
                    f"{r['audited_contrast']}: n={r['contrast_n']}, estimate={num(r['estimate'])}, "
                    f"95% CI [{num(r['lower_95'])}, {num(r['upper_95'])}]. {r['units']}.")
        rows.append([r['hypothesis'] + '\n' + r['assessment'], evidence,
                     r['limitations'] + '\n' + r['existing_sensitivity_evidence'], r['usable_conclusion']])
    return rows


def html_report(figures, tests, primary, audits):
    dataset = ROOT / 'output/h1_multipanel_20261105/dataset_overview/figures/dataset_overview.png'
    dataset_legend = dataset.with_name('dataset_overview_legend.txt').read_text()
    pieces = ['<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Current dataset: remaining hypothesis analyses</title><style>body{font:16px/1.55 system-ui,sans-serif;color:#202a32;background:#f7f8fa;margin:0}main{max-width:1400px;margin:auto;padding:32px}h1{font-size:30px}h2{margin-top:56px;border-bottom:2px solid #cbd4dc;padding-bottom:8px}h3{font-size:21px}nav{display:flex;gap:8px;flex-wrap:wrap}nav a{background:#e4edf3;padding:5px 12px;border-radius:5px}a{color:#185883}figure{margin:24px 0;background:white;padding:20px;border:1px solid #dce3e8;border-radius:7px}figure img{width:100%;height:auto}figcaption{font-size:14px;margin-top:12px;max-width:1250px}.scroll{overflow:auto;max-height:680px}table{border-collapse:collapse;width:100%;font-size:13px;background:white}th,td{text-align:left;padding:9px;border-bottom:1px solid #dce3e8;vertical-align:top;min-width:65px}th{background:#e5edf2;position:sticky;top:0}td:first-child{min-width:220px}tr:nth-child(even){background:#f2f5f7}details{padding:14px;background:#fff;border:1px solid #dce3e8;margin:14px 0}summary{cursor:pointer;font-weight:600}input{padding:9px;font:inherit;min-width:300px;margin:10px 0}.meta{color:#566674;font-size:14px}.methods{white-space:pre-line;font-size:14px}.stats-note{font-size:14px}pre{white-space:pre-wrap;overflow-wrap:anywhere;font:13px/1.5 system-ui}@media print{details{display:block}.scroll{max-height:none}nav,input{display:none}figure{break-inside:avoid}}</style><main>']
    pieces += ['<h1>Current dataset: remaining hypothesis analyses</h1>', '<p>5 November 2026 · Plots and calculated statistics</p>', '<p>' + INTRO + '</p>', '<nav>' + ''.join(f'<a href="#{h}">{h}</a>' for h in TITLES) + '<a href="#inventory">Comparison inventory</a><a href="#reliability">Reliability review</a><a href="#execution">Plan execution</a></nav>']
    pieces += ['<h2>Dataset overview</h2><figure><img src="' + html.escape(rel(dataset)) + '" alt="Broad cell-type proportions and donor dataset"><figcaption>' + html.escape(dataset_legend) + '</figcaption></figure>', '<p>' + METHODS + '</p><p>' + SCOPE + '</p>']
    pieces += ['<h2 id="inventory">Current comparison inventory</h2><p class="stats-note">One current primary comparison per hypothesis, with BH adjustment retaining all ten planned slots. H1 is carried forward from the completed simple all-immune analysis. These across-hypothesis adjusted values are separate from the within-hypothesis values used for figure symbols.</p>',
               htable(['Hypothesis', 'Current comparison', 'Physical class', 'Test', 'Donors', 'Raw p', 'BH p: ten planned'], [[r['hypothesis'], r['comparison'], r['object_class'], r['test'], r['n_donors'], num(r['p_value']), num(r['p_BH_ten_planned'])] for r in primary])]
    review = reliability_review()
    if review:
        pieces += ['<h2 id="reliability">Analysis reliability review</h2><p>' + html.escape(review['scope']) + '</p><p>' + html.escape(review['overall_assessment']) + '</p>']
        for key, heading in [('planning_issues', 'Planning and interpretation limits'), ('execution_findings', 'Independent execution checks')]:
            pieces += ['<details><summary>' + heading + '</summary><ul>' + ''.join('<li>' + html.escape(x) + '</li>' for x in review[key]) + '</ul></details>']
        pieces += [htable(['Hypothesis and assessment', 'Existing numerical evidence', 'Limits and existing sensitivity checks', 'What can be built upon'], review_rows(review)),
                   '<details><summary>Focused next steps</summary><ul>' + ''.join('<li>' + html.escape(x) + '</li>' for x in review['practical_next_steps']) + '</ul></details>',
                   '<p class="meta">A nonsignificant p value alone does not establish absence or equivalence. See <a href="https://www.amstat.org/asa/files/pdfs/P-valuestatement.pdf">the ASA statement</a> and <a href="https://doi.org/10.1007/s10654-016-0149-3">Greenland et al. (2016)</a>. This review uses the existing estimates and confidence intervals; it adds no equivalence test or post hoc effect threshold.</p>',
                   '<p>' + link(OUT / 'audit/null_result_review/reliability_review.json', 'Detailed review and numerical verification') + '</p>']
    for h, title in TITLES.items():
        group = next(r['group'] for r in figures if r['hypothesis'] == h)
        pieces += [f'<section id="{h}"><h2>{h} · {html.escape(title)}</h2><p>{html.escape(DESCRIPTIONS[h])}</p>']
        if h == 'H10':
            pieces += ['<p>Donor composition-state occupancy is shown once in <a href="#H5">H5</a>; the repeated occupancy heatmaps have been removed from this section.</p>']
        htests = [r for r in tests if r['hypothesis'] == h]
        main = [r for r in htests if is_main(r)]
        if main:
            pieces += ['<details open><summary>Primary comparisons and conditional associations</summary>', htable(STAT_HEAD, [stat_row(r) for r in main]), '</details>']
        for r in (r for r in figures if r['hypothesis'] == h):
            pieces += ['<figure><h3>' + html.escape(r['title']) + '</h3><img loading="lazy" src="' + html.escape(rel(r['path']), quote=True) + '" alt="' + html.escape(r['title'], quote=True) + '"><figcaption>' + html.escape(r['legend']) + '<br>' + link(r['path'], 'PNG') + (' · ' + link(r['svg'], 'SVG') if r.get('svg') else '') + '</figcaption></figure>']
        pieces += ['<details><summary>Methods and definitions</summary><div class="methods">' + html.escape((OUT / group / 'methods.txt').read_text()) + '</div></details>',
                   f'<details><summary>All {len(htests)} calculated tests, including sensitivities and rank tests</summary><p class="stats-note">Raw units follow the source measurement and variant. Mean differences are first group minus second; slopes retain the transformations and scaling specified in the legend. The family column identifies the adjustment family. Empty estimate or df cells mean that field does not apply to that test, not a missing comparison.</p><input aria-label="Filter {h} statistics" placeholder="Filter these statistical rows" oninput="filterRows(this)">', htable(STAT_HEAD, [stat_row(r) for r in htests]), '</details></section>']
    pieces += ['<h2 id="execution">Original-plan execution record</h2><p>' + SCOPE + '</p><p>' + link(OUT / 'execution_audit.json', 'Original conditions and complete execution record') + ' · ' + link(OUT / 'source_validation.json', 'Current-source verification') + '</p>']
    for item in audits:
        pieces += ['<details><summary>' + html.escape(item['group'].replace('_', '–').upper()) + ' execution details</summary><pre>' + html.escape(json.dumps(item['records'], indent=2, ensure_ascii=False)) + '</pre></details>']
    pieces += ['<p class="meta">The PDF contains the dataset overview, figures, legends, methods and primary statistical comparisons. This report contains the complete calculated statistical tables.</p></main><script>function filterRows(input){const q=input.value.toLowerCase();input.parentElement.querySelectorAll("tbody tr").forEach(r=>r.hidden=!r.textContent.toLowerCase().includes(q));}</script></html>']
    (OUT / 'index.html').write_text('\n'.join(pieces))


def figure_page(r, index):
    with PILImage.open(r['path']) as image:
        iw, ih = image.size
    width = 900
    display_h = width * ih / iw
    caption = p(r['legend'], 'small')
    _, caption_h = caption.wrap(width - 12, 10000)
    title = p(r['title'], 'title')
    _, title_h = title.wrap(width - 12, 10000)
    height = max(650, display_h + caption_h + title_h + 115)
    path = TMP / f'figure_{index:03}.pdf'
    document(path, [title, Image(r['path'], width=width - 12, height=display_h * (width - 12) / width), Spacer(1, 8), caption], size=(972, height))
    assert len(PdfReader(path).pages) == 1, (r['path'], height)
    return path


def pdf_report(figures, tests, primary):
    TMP.mkdir(parents=True, exist_ok=True)
    writer = PdfWriter(); writer.add_page(style.dataset_page())
    bookmarks = [('Dataset overview', 0)]
    story = [p('Measurements, models and presentation', 'title'), p(INTRO), p(METHODS), p(SCOPE),
             p('The complete calculated statistical tables, including sensitivity and rank tests, are in the accompanying HTML report. This PDF contains every figure and its legend, the current comparison inventory and the primary statistical comparisons.', 'small'),
             p('Method references', 'heading'),
             p('The component methods follow the reviewed local literature: simple linear regression in ProtocolForRapid5Plex (PDF p. 26) and Heide (PDF p. 23); Welch tests in Seay et al., Tissue distribution and clonal diversity of the T and B cell repertoire in type 1 diabetes (PDF p. 17); app state and core/peri displays in the supplied Barlow paper (methods pp. 20–22). Previously approved permutation, observed proximity and censored clinical methods retain their recorded specifications.', 'small')]
    for h, title in TITLES.items():
        story += [p(h + ' · ' + title, 'heading'), p(DESCRIPTIONS[h])]
    path = TMP / 'overview.pdf'; document(path, story, size=(792, 1008))
    bookmarks.append(('Measurements and models', len(writer.pages))); writer.append(path, import_outline=False)
    rows = [[r['hypothesis'], r['comparison'], r['object_class'], r['test'], r['n_donors'], num(r['p_value']), num(r['p_BH_ten_planned'])] for r in primary]
    path = TMP / 'inventory.pdf'
    document(path, [p('Current comparison inventory', 'title'), p('One primary comparison occupies each of the ten planned BH slots. H1 is carried forward from the completed simple all-immune analysis. Disease comparisons for H1–H8 are ND versus Aab+ versus T1D; n is the number of donors. Figure symbols use the separate within-hypothesis families stated in their legends. These rows report tests without assigning biological conclusions.', 'small'), table(['Hypothesis', 'Comparison', 'Class', 'Test', 'n', 'Raw p', 'BH p: ten'], rows, [80, 350, 95, 90, 45, 120, 120])], size=(972, 828))
    bookmarks.append(('Current comparison inventory', len(writer.pages))); writer.append(path, import_outline=False)
    review = reliability_review()
    if review:
        story = [p('Analysis reliability review', 'title'), p(review['scope']), p(review['overall_assessment']),
                 p('Planning and interpretation limits', 'heading')]
        story += [p(x, 'small') for x in review['planning_issues']]
        story += [p('Independent execution checks', 'heading')]
        story += [p(x, 'small') for x in review['execution_findings']]
        story += [p('A nonsignificant p value alone does not establish absence or equivalence. Method guidance: ASA Statement on Statistical Significance and P-Values (2016), amstat.org/asa/files/pdfs/P-valuestatement.pdf; Greenland et al. (2016), doi:10.1007/s10654-016-0149-3. No new equivalence test or post hoc effect threshold was introduced.', 'small')]
        path = TMP / 'reliability_overview.pdf'; document(path, story, size=(792, 1008))
        bookmarks.append(('Analysis reliability: execution and planning', len(writer.pages))); writer.append(path, import_outline=False)
        for suffix, selected in [('H1_H5', ['H1','H2','H3','H4','H5']), ('H6_H10', ['H6','H7','H8','H9','H10'])]:
            path = TMP / ('reliability_' + suffix + '.pdf')
            story = [p('Analysis reliability: ' + suffix.replace('_', ' to '), 'title'),
                     p('The primary p value concerns the stated disease/model comparison. The separately named contrast and its 95% interval show precision, particularly for T1D; they are not interchangeable tests.', 'small'),
                     table(['Hypothesis and assessment', 'Existing numerical evidence', 'Limits and sensitivity checks', 'What can be built upon'], review_rows(review, selected), [150,235,315,200])]
            document(path, story, size=(972, 1200))
            bookmarks.append(('Analysis reliability: ' + suffix.replace('_', ' to '), len(writer.pages))); writer.append(path, import_outline=False)
    for h, title in TITLES.items():
        group = next(r['group'] for r in figures if r['hypothesis'] == h)
        path = TMP / f'{h}_methods.pdf'
        methods = (OUT / group / 'methods.txt').read_text()
        # Group methods are included once at the first hypothesis in that group.
        if h in ['H2', 'H5', 'H6', 'H9']:
            method_story = [p(title + ': methods', 'title')] + [p(x) for x in methods.split('\n\n') if x.strip()]
            # Retain readable type and allow enough height to avoid orphaned final lines.
            method_height = 84 + sum(f.wrap(708, 10000)[1] + f.getSpaceBefore() + f.getSpaceAfter() for f in method_story)
            document(path, method_story, size=(792, max(1008, math.ceil(method_height))))
            assert len(PdfReader(path).pages) == 1, (h, method_height)
            bookmarks.append((h + ': methods', len(writer.pages))); writer.append(path, import_outline=False)
        bookmarks.append((h + ': ' + title, len(writer.pages)))
        for index, r in enumerate(figures):
            if r['hypothesis'] == h:
                bookmarks.append((r['title'], len(writer.pages)))
                writer.append(figure_page(r, index), import_outline=False)
        main = [r for r in tests if r['hypothesis'] == h and is_main(r)]
        if main:
            path = TMP / f'{h}_primary_tests.pdf'
            headers = ['Class / measurement', 'Comparison / test', 'Donors', 'Statistic / df', 'Estimate (95% CI)', 'Raw p', 'Adjusted p']
            rows = [[r.get('object_class', '') + '\n' + r['measure'], r['comparison_display'] + '\n' + r['test'], r['n_display'], num(r.get('statistic')) + '\n' + r['df_display'], r['effect_display'], num(r['p_value']), num(r['adjusted'])] for r in main]
            document(path, [p(title + ': calculated tests', 'title'), p('Adjusted p values use the within-hypothesis families specified in the figure legends. Estimates are slopes, donor mean differences, or the named model coefficient, with their individual 95% intervals. Empty estimate or df fields do not apply to that test. Complete sensitivity and rank-test results are in the HTML report.', 'small'), table(headers, rows, [190, 205, 55, 100, 170, 90, 90])], size=(972, 1008))
            bookmarks.append((h + ': primary statistics', len(writer.pages))); writer.append(path, import_outline=False)
    total = len(writer.pages)
    for i, page in enumerate(writer.pages):
        w, h = float(page.mediabox.width), float(page.mediabox.height)
        buf = io.BytesIO(); c = canvas.Canvas(buf, pagesize=(w, h)); c.setFont('DVS', 8)
        c.setFillColor(colors.HexColor('#65707b')); c.drawString(22, 12, 'Current dataset: remaining hypothesis analyses | 5 November 2026')
        c.drawRightString(w - 22, 12, f'{i + 1} / {total}'); c.save(); page.merge_page(PdfReader(buf).pages[0])
    for title, index in bookmarks:
        writer.add_outline_item(title, index)
    writer.add_metadata({'/Title': 'Current dataset: remaining hypothesis analyses', '/Subject': 'Plots and calculated statistics without biological interpretation'})
    with FINAL.open('wb') as f:
        writer.write(f)
    return dict(pdf_pages=total, pdf_sha256=hashlib.sha256(FINAL.read_bytes()).hexdigest(), bookmarks=[dict(title=t, page_1based=i + 1) for t, i in bookmarks])


def main():
    figures = load_figures(); tests = load_tests(); primary = primary_inventory(); audits = audit_records()
    (OUT / 'figure_manifest.json').write_text(json.dumps(figures, ensure_ascii=False, indent=2) + '\n')
    html_report(figures, tests, primary, audits)
    validation = dict(status='passed', figures=len(figures), calculated_tests=len(tests), primary_slots=len(primary),
                      dataset_first=True, uncomputed_public_comparisons=0, biological_interpretation_added=False,
                      prism_exports=0, figures_by_hypothesis={h: sum(r['hypothesis']==h for r in figures) for h in TITLES},
                      tests_by_hypothesis={h: sum(r['hypothesis']==h for r in tests) for h in TITLES})
    if '--html-only' not in sys.argv:
        validation.update(pdf_report(figures, tests, primary))
    (OUT / 'package_validation.json').write_text(json.dumps(validation, ensure_ascii=False, indent=2) + '\n')
    print(json.dumps({k:v for k,v in validation.items() if k!='bookmarks'}, indent=2))


if __name__ == '__main__':
    main()
