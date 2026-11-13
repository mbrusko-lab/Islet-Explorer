"""Display calculated subtype comparisons from the simple donor regressions."""
from pathlib import Path
import html
import json
import os
import string
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / 'output/h1_immune_subtypes_20261105/data'
OUT = ROOT / 'output/h1_immune_subtypes_simple_20261105'
FIG = OUT / 'figures'
STAT = OUT / 'statistics'
GROUPS = ['ND', 'Aab+', 'T1D']
COLORS = {'ND': '#3778a8', 'Aab+': '#c26736', 'T1D': '#34854f'}
ASSOC = 'simple_beta_density_slope'
FRACTION = 'immune_localization_fraction'
DENSITY = 'immune_density_core_mm2'
ENDPOINT_LABELS = {ASSOC: 'β-containing: simple regression slope',
                   FRACTION: 'β-absent: core immune fraction',
                   DENSITY: 'β-absent: core immune density'}
YLABELS = {ASSOC: 'β-cell density vs core fraction\n(standardized slope)',
           FRACTION: 'Subtype cells in core (%)\nof core + peri subtype cells',
           DENSITY: 'Core subtype cells/mm²'}
COORDS = []
AXES = []
MANIFEST = {'summary_figures': [], 'detail_figures': []}
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 10,
                     'axes.titlesize': 11, 'axes.labelsize': 10,
                     'xtick.labelsize': 9, 'ytick.labelsize': 9,
                     'axes.spines.top': False, 'axes.spines.right': False,
                     'svg.fonttype': 'none', 'pdf.fonttype': 42})


def load_data():
    global mapping, raw, values, means, tests, regional
    mapping = pd.read_csv(SOURCE / 'subtype_mapping.csv').sort_values('plot_order')
    raw = pd.read_csv(SOURCE / 'h1_subtype_objects.csv', dtype={'case_id': str})
    values = pd.read_csv(STAT / 'donor_values.csv', dtype={'case_id': str})
    means = pd.read_csv(STAT / 'group_means.csv')
    tests = pd.read_csv(STAT / 'combined_tests.csv')
    tests = tests[tests.status.eq('estimated') & np.isfinite(tests.p_value)].copy()
    regional = pd.read_csv(SOURCE / 'subtype_regional_density_by_donor.csv', dtype={'case_id': str})
    assert len(tests) and np.isfinite(tests.p_value).all()


def eligible_groups(sid, endpoint, detail=False):
    q = tests[tests.subtype_id.eq(sid) & tests.endpoint.eq(endpoint) & tests.test.eq('Welch t-test')]
    if detail:
        q = q[q.group_1.eq('ND') & q.group_2.eq('Aab+')]
    selected = set(q.group_1) | set(q.group_2)
    return [g for g in GROUPS if g in selected]


def public_tests(sid):
    q = tests[tests.subtype_id.eq(sid)].copy()
    keep = []
    for r in q.itertuples():
        groups = eligible_groups(sid, r.endpoint)
        if r.test in ['Welch t-test', 'Wilcoxon rank-sum']:
            keep.append(r.group_1 in groups and r.group_2 in groups)
        else:
            keep.append(len(groups) == 3)
    return q[np.array(keep, dtype=bool)]


def short_label(sid):
    r = mapping.set_index('subtype_id').loc[sid]
    if r.subtype_family == 'macrophage_profile':
        return r.subtype_label.replace(' LGALS3', '\nLGALS3')
    return {'macrophage_all': 'All macrophages',
            'hematopoietic_cd45_unsubtyped': 'CD45+ (unsubtyped)',
            't_cell_unsubtyped': 'T cells (unsubtyped)'}.get(sid, r.subtype_label)


def star(p):
    return '***' if p < .001 else '**' if p < .01 else '*' if p < .05 else ''


def finish_axis(ax, start, context, sid, endpoint):
    limx, limy = ax.get_xlim(), ax.get_ylim()
    for row in COORDS[start:]:
        row.update(xmin=limx[0], xmax=limx[1], ymin=limy[0], ymax=limy[1])
        assert limx[0] <= row['x'] <= limx[1]
        for key in ['y', 'lower', 'upper']:
            if key in row and np.isfinite(row[key]):
                assert limy[0] <= row[key] <= limy[1], (context, sid, endpoint, key, row)
    AXES.append(dict(figure=context, subtype_id=sid, endpoint=endpoint,
                     xlim=list(limx), ylim=list(limy), coordinates=len(COORDS)-start))


def dots(ax, sid, endpoint, groups, context):
    assert len(groups) >= 2
    d = values[values.subtype_id.eq(sid) & values.endpoint.eq(endpoint) & np.isfinite(values.value)]
    m = means[means.subtype_id.eq(sid) & means.endpoint.eq(endpoint)].set_index('donor_status')
    mult = 100 if endpoint == FRACTION else 1
    yy_all, ns, start = [0.], [], len(COORDS)
    ax.axhline(0, color='#a7a7a7', lw=.7, ls='--', zorder=0)
    for x, g in enumerate(groups):
        q = d[d.donor_status.eq(g)].sort_values('case_id')
        assert len(q) >= 2
        xx = x + np.linspace(-.14, .14, len(q))
        yy = q.value.to_numpy() * mult
        ax.scatter(xx, yy, s=25, color=COLORS[g], zorder=4)
        yy_all.extend(yy)
        for px, r in zip(xx, q.itertuples()):
            COORDS.append(dict(figure=context, subtype_id=sid, endpoint=endpoint, kind='donor',
                               case_id=r.case_id, donor_status=g, x=px, y=r.value*mult))
        r = m.loc[g]
        assert np.isfinite([r['mean'], r.lower, r.upper]).all()
        ax.errorbar(x+.25, r['mean']*mult,
                    yerr=[[(r['mean']-r.lower)*mult], [(r.upper-r['mean'])*mult]],
                    fmt='D', ms=4, color='#222', lw=1.1, capsize=3, zorder=5)
        yy_all.extend([r['mean']*mult, r.lower*mult, r.upper*mult])
        COORDS.append(dict(figure=context, subtype_id=sid, endpoint=endpoint, kind='group_mean',
                           donor_status=g, x=x+.25, y=r['mean']*mult,
                           lower=r.lower*mult, upper=r.upper*mult))
        ns.append(len(q))
    lo, hi = min(yy_all), max(yy_all)
    span = max(hi-lo, .1 if endpoint == ASSOC else 1.)
    cursor = hi + .10*span
    t = tests[tests.subtype_id.eq(sid) & tests.endpoint.eq(endpoint)]
    omnibus = t[t.test.eq('Welch one-way ANOVA')]
    if len(groups) == 3 and len(omnibus):
        sig = star(omnibus.iloc[0].p_for_figure)
        if sig:
            ax.plot([0, 2], [cursor, cursor], color='#222', lw=.8)
            for i in range(3):
                ax.plot([i, i], [cursor-.025*span, cursor], color='#222', lw=.8)
            ax.text(1, cursor, 'Overall '+sig, ha='center', va='bottom', fontsize=8)
            cursor += .19*span
    for r in t[t.test.eq('Welch t-test')].itertuples():
        if r.group_1 in groups and r.group_2 in groups and star(r.p_for_figure):
            a, b = groups.index(r.group_1), groups.index(r.group_2)
            ax.plot([a, a, b, b], [cursor, cursor+.025*span, cursor+.025*span, cursor], lw=.8, color='#222')
            ax.text((a+b)/2, cursor+.025*span, star(r.p_for_figure), ha='center', va='bottom', fontsize=10)
            cursor += .19*span
    ax.set(xticks=range(len(groups)), xticklabels=[f'{g}\nn={n}' for g, n in zip(groups, ns)],
           xlim=(-.4, len(groups)-.4), ylim=(lo-.07*span, cursor+.11*span))
    finish_axis(ax, start, context, sid, endpoint)


def save_figure(fig, stem):
    path = FIG / f'{stem}.png'
    fig.savefig(path, dpi=200, facecolor='white')
    fig.savefig(FIG / f'{stem}.svg', facecolor='white')
    plt.close(fig)
    return str(path)


def summary(ids, endpoint, stem, title, detail=False):
    ids = [sid for sid in ids if len(eligible_groups(sid, endpoint, detail)) >= 2]
    if not ids:
        return
    cols = min(3, len(ids)) if len(ids) <= 6 else 4
    rows = int(np.ceil(len(ids)/cols))
    fig, axes = plt.subplots(rows, cols, figsize=(12.6, 3.7*rows+1.4), squeeze=False)
    fig.subplots_adjust(left=.08, right=.985, bottom=.13 if rows<3 else .095,
                        top=.83 if rows<3 else .88, wspace=.44, hspace=.63)
    fig.suptitle(title, fontsize=16, y=.98)
    fig.text(.5, .925 if rows<3 else .945,
             'ND and Aab+ on an enlarged scale' if detail else 'Disease comparisons',
             ha='center', fontsize=11)
    groups_by_subtype = {}
    for i, (ax, sid) in enumerate(zip(axes.flat, ids)):
        groups = eligible_groups(sid, endpoint, detail)
        groups_by_subtype[sid] = groups
        dots(ax, sid, endpoint, groups, stem)
        ax.set_title(short_label(sid), pad=10)
        if i % cols == 0:
            ax.set_ylabel(YLABELS[endpoint], fontsize=9 if endpoint == ASSOC else 10)
    for ax in list(axes.flat)[len(ids):]:
        fig.delaxes(ax)
    fig.text(.08, .060 if rows<3 else .040,
             'Points: donors; n: donors used. Black diamonds and bars: group means and 95% CIs. Each panel has its own y-axis.', fontsize=9)
    fig.text(.08, .025 if rows<3 else .017,
             'Asterisks use the multiple-comparison correction described in the legend. All calculated comparisons are retained.', fontsize=8.5)
    path = save_figure(fig, stem)
    MANIFEST['summary_figures'].append(dict(title=title, path=path, endpoint=endpoint,
        subtype_ids=ids, groups_by_subtype=groups_by_subtype, detail=detail))


def region_plot(ax, sid, subset, groups, context):
    q = regional[regional.subtype_id.eq(sid) & regional.beta_subset.eq(subset) & regional.available]
    order, hi, start = ['core', 'peri20', 'outer20_100'], 0., len(COORDS)
    for g in groups:
        t = q[q.donor_status.eq(g)].pivot(index='case_id', columns='region', values='immune_density_mm2').reindex(columns=order)
        for donor, r in t.iterrows():
            ax.plot(range(3), r.to_numpy(), 'o-', color=COLORS[g], alpha=.25, lw=.65, ms=2.7)
            for i, y in enumerate(r):
                COORDS.append(dict(figure=context, subtype_id=sid, endpoint='regional_'+subset,
                    kind='donor_region', case_id=donor, donor_status=g, region=order[i], x=i, y=y))
        ax.plot(range(3), t.mean().to_numpy(), 'D-', color=COLORS[g], lw=1.7, ms=4, label=f'{g}: {len(t)} donors')
        hi = max(hi, float(t.max().max()))
    ax.set(xticks=range(3), xticklabels=['Core', 'Peri\n0–20 µm', 'Surrounding\n20–100 µm'],
           ylabel='Subtype immune cells/mm²', ylim=(-.025*max(hi, 1), max(hi, 1)*1.25), xlim=(-.15, 2.18))
    ax.legend(frameon=False, fontsize=8, loc='upper left', ncol=len(groups), handlelength=.9)
    finish_axis(ax, start, context, sid, 'regional_'+subset)


def per_type(sid):
    eg = {ep: eligible_groups(sid, ep) for ep in ENDPOINT_LABELS}
    if not any(eg.values()):
        return
    association = len(eg[ASSOC]) >= 2
    absent = [ep for ep in [FRACTION, DENSITY] if len(eg[ep]) >= 2]
    rows = []
    if association:
        rows.append([('scatter', g) for g in eg[ASSOC]])
    regions = []
    if association:
        regions.append(('region', 'beta_positive'))
    if absent:
        regions.append(('region', 'beta_absent'))
    rows.append(regions)
    if association:
        r = [('dots', ASSOC)]
        if len(eg[ASSOC]) == 3 and len(eligible_groups(sid, ASSOC, True)) == 2:
            r.append(('zoom', ASSOC))
        rows.append(r)
    if absent:
        rows.append([('dots', ep) for ep in absent])
    fig = plt.figure(figsize=(12.6, 3.55*len(rows)+1.5))
    gs = fig.add_gridspec(len(rows), 6, left=.08, right=.975, top=.84 if len(rows)<3 else .89, bottom=.13 if len(rows)<3 else .105,
                         hspace=.85, wspace=.9)
    label = mapping.set_index('subtype_id').loc[sid, 'subtype_label']
    fig.suptitle(label, fontsize=17, y=.98)
    fig.text(.5, .925 if len(rows)<3 else .945, 'Islet measurements, regional densities, and donor comparisons', ha='center', fontsize=11)
    panels, n = [], 0
    q = raw[raw.subtype_id.eq(sid)]
    model_donors = set(values[values.subtype_id.eq(sid) & values.endpoint.eq(ASSOC)].case_id)
    p = q[q.beta_subset.eq('beta_positive') & q.subtype_present_nearby & q.case_id.isin(model_donors)]
    scatter_hi = max(float(p.beta_density_mm2.max()), 1) if len(p) else 1
    for row_i, row in enumerate(rows):
        for col_i, (kind, key) in enumerate(row):
            width = 6 // len(row)
            ax = fig.add_subplot(gs[row_i, col_i*width:(col_i+1)*width])
            letter = string.ascii_uppercase[n]
            ax.text(-.05 if len(row)==1 else -.12, 1.09, letter, transform=ax.transAxes, fontweight='bold', fontsize=14)
            n += 1
            if kind == 'scatter':
                a = p[p.donor_status.eq(key)]
                start = len(COORDS)
                ax.scatter(a.immune_localization_fraction*100, a.beta_density_mm2,
                           color=COLORS[key], alpha=.5, s=12, linewidths=0)
                ax.set(title=f'{key} · {len(a)} islets / {a.case_id.nunique()} donors',
                       xlim=(-3, 103), ylim=(-.04*scatter_hi, scatter_hi*1.08),
                       xlabel='Subtype cells in core (%)\nof core + peri subtype cells', ylabel='Core β cells/mm²')
                for r in a.itertuples():
                    COORDS.append(dict(figure=sid, subtype_id=sid, endpoint='raw_association', kind='islet',
                        case_id=r.case_id, islet_id=r.islet_id, donor_status=key,
                        x=r.immune_localization_fraction*100, y=r.beta_density_mm2))
                finish_axis(ax, start, sid, sid, 'raw_association')
                caption = f'{key}: individual islets entering the simple donor regressions.'
                groups = [key]
            elif kind == 'region':
                groups = eg[ASSOC] if key == 'beta_positive' else [g for g in GROUPS if any(g in eg[ep] for ep in absent)]
                region_plot(ax, sid, key, groups, sid)
                text = 'with β cells' if key == 'beta_positive' else 'without β cells'
                ax.set_title('Regional density: islets '+text, pad=10)
                caption = f'All eligible islets {text} in the displayed disease groups; thin lines show donor means and thick lines disease means.'
            else:
                groups = eligible_groups(sid, key, kind == 'zoom')
                dots(ax, sid, key, groups, sid)
                title = ('Simple regression: ND–Aab+ enlarged' if kind == 'zoom' else 'Simple regression: disease comparison') if key == ASSOC else 'Islets without β cells'
                ax.set(title=title)
                ax.set_ylabel(YLABELS[key], fontsize=9 if key == ASSOC else 10)
                caption = ENDPOINT_LABELS[key]+('; ND–Aab+ enlarged scale.' if kind == 'zoom' else '.')
            panels.append(dict(letter=letter, kind=kind, key=key, groups=groups, caption=caption))
    fig.text(.08, .047, 'Core: islet outline. Peri: 0–20 µm outside the core. Surrounding tissue: 20–100 µm outside the core.', fontsize=9)
    fig.text(.08, .023, 'Comparison panels: donor points, group means, and 95% CIs. n counts donors. Asterisks mark corrected p-values.', fontsize=9)
    path = save_figure(fig, 'detail_'+sid)
    MANIFEST['detail_figures'].append(dict(subtype_id=sid, title=label, path=path, panels=panels))


COMMON_LEGEND = [
('Cohort and immune identities', 'The existing cohort contains 1,219 eligible physical islets: 866 with at least one accepted β cell and 353 without β cells. The 17 mutually exclusive immune phenotypes follow the app source labels. All immune cells and all 12 macrophage profiles pooled are additional reference analyses. Endocrine clusters remain separate. Cell identities, acquisition-edge exclusions, and region geometry are unchanged.'),
('Regions and image examples', 'Core is the entire islet outline. Peri is the existing 0–20 µm region outside the core. Surrounding tissue is the tissue-clipped 20–100 µm annulus after excluding other endocrine cores and peri regions; it is not a separately segmented exocrine compartment. The real CODEX images below illustrate these regions with all-immune rings. Scale bars: 50 µm. DAPI blue, CHGA green, CD45 red; core yellow, peri cyan, surrounding lilac; accepted immune cells white rings and β cells green rings.'),
('Measurements', 'Subtype core fraction is its core cell count divided by its core-plus-peri count. Fraction analyses use islets containing that subtype in core or peri. Densities are subtype counts divided by actual region area in mm² and retain observed zero counts. Regional panels display donor means across all eligible islets in the corresponding β-cell subset and disease groups, followed by equal-donor disease means.'),
('Simple linear regression in islets containing β cells', 'For each donor and subtype, ordinary linear regression relates β-cell density to the subtype core fraction using an intercept and one slope, with no adjustment variables. The response is standardized across subtype-present β-containing islets and the fraction within each donor, matching the preceding scaling convention. A donor regression uses at least three qualifying islets with variation in the fraction. Scatter panels display the islets entering these donor regressions. Disease comparisons use one slope per donor with equal donor weight.'),
('Islets without β cells', 'Core subtype fraction and core subtype density are averaged within each donor before disease comparison. The density calculation retains all 353 eligible β-absent islets, including zero counts. Fractions use the islets containing the subtype in core or peri. No adjustment variables are included.'),
('Statistics and plot symbols', 'Welch one-way ANOVA and two-sided pairwise Welch t-tests compare donor values. Calculated Kruskal–Wallis and Wilcoxon rank-sum tests are also supplied. Benjamini–Hochberg correction uses 17 planned individual-subtype overall tests or 51 planned individual-subtype disease-pair tests, separately for each endpoint and test family. All-immune and pooled-macrophage references use their own three-pair correction and unadjusted overall tests. Stars use these corrected p-values: * p < 0.05, ** p < 0.01, *** p < 0.001. A three-group bracket denotes the overall test; a two-group bracket denotes that pair. Colored points represent donors; black diamonds and bars show arithmetic means and 95% t confidence intervals. Confidence intervals are displayed in full, including limits below zero or above 100%. Panels include disease groups participating in a calculated Welch pairwise comparison. All calculated comparisons are retained regardless of p-value; tables list only calculated tests.')]


def url(path):
    return os.path.relpath(path, OUT)


def img(path, alt):
    return f'<a href="{html.escape(url(path))}"><img src="{html.escape(url(path))}" alt="{html.escape(alt)}"></a>'


def table(frame):
    return frame.to_html(index=False, classes='data', border=0, na_rep='', float_format=lambda x: f'{x:.6g}')


def write_html():
    overview = ROOT / 'output/h1_multipanel_20261105/dataset_overview'
    MANIFEST['dataset_figure'] = str(overview / 'figures/dataset_overview.png')
    MANIFEST['example_images'] = [str(ROOT / f'output/h1_multipanel_20261105/examples/{s}_chga_regions_cells.png') for s in ['beta_positive', 'beta_absent']]
    p = ['''<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Immune subtype comparisons: simple regression</title><style>body{margin:0;background:#f3f5f7;color:#20262d;font:16px/1.5 system-ui,sans-serif}main{max-width:1400px;margin:auto;padding:24px}section,header{background:white;padding:28px;margin-bottom:24px;border-radius:6px}h1{font-size:28px}h2{font-size:23px}h3{font-size:18px}img{width:100%;display:block}a{color:#215b83}p{max-width:1150px}nav{display:flex;gap:16px;flex-wrap:wrap}.scroll{overflow:auto}table{border-collapse:collapse;width:100%;font-size:12px;margin:14px 0}th,td{padding:7px;text-align:left;border-bottom:1px solid #dce2e7}th{background:#eaf0f3}tr:nth-child(even){background:#f7f9fa}.examples{display:grid;grid-template-columns:1fr 1fr;gap:18px}.note{font-size:14px;color:#53606a}summary{cursor:pointer;font-weight:bold}.subtypes{columns:3}@media(max-width:800px){main{padding:8px}section,header{padding:16px}.examples{grid-template-columns:1fr}.subtypes{columns:1}}</style><main><header><h1>Immune subtype comparisons</h1><p>Simple donor regressions and disease comparisons using the existing app measurements. Prepared 5 November 2026.</p><nav><a href="#dataset">Dataset overview</a><a href="#methods">Measurements and methods</a><a href="#summary">Disease comparisons</a><a href="#details">Subtype details and statistics</a></nav></header>''',
         '<section id="dataset"><h2>Figure 1. Complete dataset overview</h2>', img(MANIFEST['dataset_figure'], 'Complete dataset with broad cell types'),
         '<p>'+html.escape((overview / 'figures/dataset_overview_legend.txt').read_text())+'</p></section><section id="methods"><h2>Measurements and methods</h2>']
    for title, body in COMMON_LEGEND:
        p += [f'<h3>{html.escape(title)}</h3><p>{html.escape(body)}</p>']
    p += ['<div class="examples">']
    for path in MANIFEST['example_images']:
        p.append(img(path, 'CODEX image showing the measured regions'))
    p += ['</div><p class="note">T1D donor 6533: Islet 63 contains β cells; Islet 46 contains none. These examples show the established technique.</p></section><section id="summary"><h2>Disease comparisons</h2>']
    for r in MANIFEST['summary_figures']:
        p += [f'<h3>{html.escape(r["title"])}</h3>', img(r['path'], r['title'])]
    p += ['</section><section id="details"><h2>Subtype details and statistics</h2><ul class="subtypes">']
    for r in MANIFEST['detail_figures']:
        p.append(f'<li><a href="#{r["subtype_id"]}">{html.escape(r["title"])}</a></li>')
    p.append('</ul></section>')
    for r in MANIFEST['detail_figures']:
        sid = r['subtype_id']
        p += [f'<section id="{sid}"><h2>{html.escape(r["title"])}</h2>', img(r['path'], r['title'])]
        p.append('<p class="note">'+' '.join(html.escape(z['letter']+'. '+z['caption']) for z in r['panels'])+'</p>')
        gm = means[means.subtype_id.eq(sid)].copy()
        gm = gm[[rr.donor_status in eligible_groups(sid, rr.endpoint) for rr in gm.itertuples()]]
        gm = gm[['endpoint', 'donor_status', 'n_donors', 'n_islets', 'mean', 'lower', 'upper']]
        for ep in [FRACTION]:
            gm.loc[gm.endpoint.eq(ep), ['mean', 'lower', 'upper']] *= 100
        gm['endpoint'] = gm.endpoint.map(ENDPOINT_LABELS)
        gm = gm.rename(columns={'endpoint': 'Measurement', 'donor_status': 'Disease', 'n_donors': 'Donors',
            'n_islets': 'Islets', 'mean': 'Mean', 'lower': '95% CI lower', 'upper': '95% CI upper'})
        p += ['<h3>Group summaries</h3><div class="scroll">', table(gm), '</div>']
        t = public_tests(sid)
        t['endpoint'] = t.endpoint.map(ENDPOINT_LABELS)
        t['df_display'] = [f'{a:g}, {b:.5g}' if np.isfinite(a) else f'{d:.5g}' if np.isfinite(d) else ''
                           for a, b, d in zip(t.df_num, t.df_den, t.df)]
        t = t[['endpoint', 'test', 'comparison', 'n_donors', 'statistic', 'df_display', 'p_value', 'p_for_figure']]
        t = t.rename(columns={'endpoint': 'Measurement', 'test': 'Test', 'comparison': 'Comparison', 'n_donors': 'Donors',
            'statistic': 'Statistic', 'df_display': 'Degrees of freedom', 'p_value': 'Raw p', 'p_for_figure': 'p after stated correction'})
        p += ['<h3>Calculated statistics</h3><div class="scroll">', table(t), '</div>']
        v = values[values.subtype_id.eq(sid) & np.isfinite(values.value)].copy()
        v = v[[rr.donor_status in eligible_groups(sid, rr.endpoint) for rr in v.itertuples()]]
        v.loc[v.endpoint.eq(FRACTION), 'value'] *= 100
        v['endpoint'] = v.endpoint.map(ENDPOINT_LABELS)
        v = v[['endpoint', 'case_id', 'donor_status', 'n_islets', 'value']].rename(columns={
            'endpoint': 'Measurement', 'case_id': 'Donor', 'donor_status': 'Disease', 'n_islets': 'Islets', 'value': 'Donor value'})
        p += ['<details><summary>Donor measurements</summary><div class="scroll">', table(v),
              '</div><p class="note">Fractions are percentages. Slopes use the standardization stated above; densities are cells/mm².</p></details></section>']
    p += ['<section><h2>Analysis files</h2><ul>']
    links = [(STAT / 'combined_tests.csv', 'Calculated statistical tests'), (STAT / 'methods.txt', 'Statistical methods'),
             (SOURCE / 'subtype_mapping.csv', 'Source immune subtype definitions'),
             (ROOT / 'output/pdf/Immune_subtypes_simple_model_20261105.pdf', 'Figure and statistics PDF')]
    for path, label in links:
        p.append(f'<li><a href="{html.escape(url(path))}">{html.escape(label)}</a></li>')
    p += ['</ul><p class="note">Source measurements: November 2 component-app data matched to the November 4 production data receipt.</p></section></main></html>']
    (OUT / 'index.html').write_text(''.join(p))
    (OUT / 'figure_legends.json').write_text(json.dumps(COMMON_LEGEND, indent=2, ensure_ascii=False)+'\n')


def main():
    load_data()
    FIG.mkdir(parents=True, exist_ok=True)
    broad = mapping[mapping.subtype_family.isin(['nonmacrophage', 'macrophage_aggregate'])].subtype_id.tolist()
    macrophage = mapping[mapping.subtype_family.eq('macrophage_profile')].subtype_id.tolist()
    for prefix, ids, label in [('broad', broad, 'Immune cell classes'), ('macrophage', macrophage, 'Macrophage phenotypes')]:
        for detail in [False, True]:
            summary(ids, ASSOC, prefix+'_association_'+('detail' if detail else 'full'),
                    label+': immune localization and β-cell density', detail)
        for ep, suffix, text in [(FRACTION, 'fraction', 'core fraction'), (DENSITY, 'density', 'core density')]:
            summary(ids, ep, prefix+'_beta_absent_'+suffix, label+': '+text+' in islets without β cells')
    for sid in mapping.subtype_id:
        per_type(sid)
    write_html()
    (OUT / 'figure_manifest.json').write_text(json.dumps(MANIFEST, indent=2, ensure_ascii=False)+'\n')
    (OUT / 'audit').mkdir(exist_ok=True)
    pd.DataFrame(COORDS).to_csv(OUT / 'audit/figure_coordinates.csv', index=False)
    validation = dict(status='passed', summary_figures=len(MANIFEST['summary_figures']),
        subtype_details=len(MANIFEST['detail_figures']), axes=len(AXES), coordinate_rows=len(COORDS),
        all_coordinates_and_confidence_limits_in_bounds=True, only_calculated_comparisons=True,
        displayed_test_rows=sum(len(public_tests(r['subtype_id'])) for r in MANIFEST['detail_figures']),
        no_prism_exports=True, axes_metadata=AXES)
    (OUT / 'figure_validation.json').write_text(json.dumps(validation, indent=2)+'\n')
    print(json.dumps({k: v for k, v in validation.items() if k != 'axes_metadata'}, indent=2))


if __name__ == '__main__':
    main()
