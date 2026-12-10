# %% [markdown]
# # 50 · Data by subject age
#
# Every place the PubApp carries subject age, and every per-subject quantity it serves, laid out
# against age. This notebook reports measurements and rank correlations only; it draws no
# conclusions from them.
#
# **Where age enters the app**
#
# | App place | Column it reads | Source file |
# |---|---|---|
# | Plot tab, Data controls: *Subject Age (years)* slider | `age` per object | `summary/islets.parquet` |
# | Plot tab, *Against a subject clinical value*: Age (years) | `age` per object | `summary/islets.parquet` |
# | Trajectory tab, subject fields: Age (years), Age group | `age_years_npod`, `age_group` | `donor_metadata.csv` |
# | Registered workbook, subject scores | `age_years` | `workbook_donor_scores.csv` |
# | Segmentation panel title (", age N") | `age` (rounded) | `summary/islets.parquet` |
# | H5AD object table | `age` | `adata_ins_root.h5ad` |
#
# Sections:
# 1. the same subject's age in every source;
# 2. age by subject status (and sex);
# 3. the Plot tab's age slider;
# 4. the clinical card's age Spearman, recomputed;
# 5. every per-subject served quantity against age (Spearman over all subjects, and within each status);
# 6. object-level distributions per subject, ordered by age.
#
# Statistics: Spearman's ρ (the clinical card's method: `cor.test(..., method = "spearman", exact = FALSE)`,
# at least 4 subjects and 2 distinct values on each axis) and Kruskal–Wallis. p values are unadjusted.

# %%
import sys; sys.path.insert(0, '.')
from pubapp_common import *
import duckdb, anndata
from scipy import stats
REF = app_reference('plot')
TYP = app_reference('plot_types')
comp = read_parquet('summary/islets.parquet')
comp['case_id'] = comp['Case ID'].astype(str)
dm = donor_metadata().assign(case_id=lambda d: d.case_id.astype(str)).set_index('case_id')
STATUS_OF = {'No Diabetes': 'ND', 'Autoantibody Positive': 'Aab+', 'Type 1 Diabetes': 'T1D'}
dm['donor_status'] = dm.donor_type.map(STATUS_OF)
print(len(dm), 'subjects;', len(comp), 'served objects')


def spearman(x, y):
    """The clinical card's rule: ≥4 complete pairs and ≥2 distinct values per axis, else none."""
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = np.asarray(x)[ok], np.asarray(y)[ok]
    if len(x) < 4 or len(np.unique(x)) < 2 or len(np.unique(y)) < 2:
        return np.nan, np.nan, len(x)
    r = stats.spearmanr(x, y)
    return r.statistic, r.pvalue, len(x)


# %% [markdown]
# ## 1. One age per subject, in every source
#
# The nPOD value in `donor_metadata.csv` (`age_years_npod`) is the reference. Each per-object table
# must carry exactly one age per subject, equal to it. Subject 112's nPOD age is 3.72 (an older frozen
# H5AD carried 3.00).

# %%
src = pd.DataFrame({'nPOD (donor_metadata)': dm.age_years_npod})
per_donor_unique = {}
def add(name, df, col, key='case_id'):
    g = df.groupby(df[key].astype(str))[col]
    per_donor_unique[name] = int(g.nunique(dropna=False).max())
    src[name] = g.first().astype(float)
add('islets.parquet age', comp, 'age')
add('islets.parquet age_years_npod', comp, 'age_years_npod')
for f in ('targets', 'markers'):
    t = read_parquet(f'summary/{f}.parquet')
    add(f'{f}.parquet age', t, 'age', key='Case ID')
h5 = anndata.read_h5ad(DATA / 'adata_ins_root.h5ad', backed='r').obs
h5 = h5.assign(case_id=h5.case_id_str.astype(str).str.lstrip('0'))
add('adata_ins_root.h5ad age', h5, 'age')
wb = pd.read_csv(DATA / 'workbook_donor_scores.csv', dtype={'case_id': str})
src['workbook_donor_scores.csv age_years'] = wb.set_index('case_id').age_years.astype(float)
kept = pd.read_csv(TYP / 'types_kept_rows.csv', dtype={'case_id': str})
add('Plot tab clinical value (app)', kept, 'clin_age')
src = src.loc[status_order(dm.reset_index(), 'donor_status', 'case_id')]
src.insert(0, 'status', dm.donor_status)
display(src)
check('sources', 'each per-object table has one age per subject', per_donor_unique, max(per_donor_unique.values()) == 1)
check('sources', 'every source lists the same 20 subjects', int(src.drop(columns='status').notna().all(axis=1).sum()),
      src.drop(columns='status').notna().all().all() and len(src) == 20)
dev = (src.drop(columns=['status']).sub(src['nPOD (donor_metadata)'], axis=0)).abs().max().max()
check('sources', 'every source equals the nPOD age', f'max |Δ| = {dev:.2g}', dev < 1e-9)
check('sources', 'subject 112 age = 3.72', src.loc['112', 'islets.parquet age'], abs(src.loc['112', 'islets.parquet age'] - 3.72) < 1e-9)
check('sources', 'subject 78 absent', '78' in src.index, '78' not in src.index)

# Age group label: the app shows it as stored; the stored labels follow a 13-year cut.
grp = comp.groupby('case_id').age_group.first()
rule = np.where(dm.age_years_npod < 13, '<13', '>=13')
check('sources', 'age_group in islets.parquet = donor_metadata age_group', '',
      (grp.reindex(dm.index) == dm.age_group).all())
check('sources', 'age_group = "<13" exactly when age < 13', '', (dm.age_group.values == rule).all())
# Sex travels with age in the same tables
sex = pd.DataFrame({'meta': dm.sex.str[0], 'islets': comp.groupby('case_id').gender.first(),
                    'workbook': wb.set_index('case_id').sex.astype(str).str[0]})
check('sources', 'sex agrees across donor_metadata, islets.parquet and the workbook', '',
      (sex.nunique(axis=1) == 1).all())

# %% [markdown]
# ## 2. Age by subject status
#
# Each point is a subject. The table gives the count, range and median per status, the age-group ×
# status counts and the sex × status counts. Kruskal–Wallis compares the three statuses' subject ages.

# %%
D = dm[['donor_status', 'age_years_npod', 'age_group', 'sex']].rename(columns={'age_years_npod': 'age'})
summ = D.groupby('donor_status').age.agg(n='size', min='min', q1=lambda s: s.quantile(.25), median='median',
                                          q3=lambda s: s.quantile(.75), max='max').reindex(STATUSES)
display(summ.round(2))
print('subjects by age group × status'); display(pd.crosstab(D.age_group, D.donor_status)[list(STATUSES)])
print('subjects by sex × status'); display(pd.crosstab(D.sex, D.donor_status)[list(STATUSES)])
H, p = stats.kruskal(*[D.age[D.donor_status == s] for s in STATUSES])
note('status', 'Kruskal–Wallis, subject age across ND / Aab+ / T1D', f'H = {H:.3f}, p = {p:.4g}')
note('status', 'subjects under 13 / 13 and over', f'{(D.age < 13).sum()} / {(D.age >= 13).sum()}')
gap = np.sort(D.age.values); i = np.argmax(np.diff(gap))
note('status', 'largest gap between consecutive subject ages', f'{gap[i]:.2f} → {gap[i+1]:.2f} y')

fig, axes = plt.subplots(1, 2, figsize=(14, 4.5), gridspec_kw={'width_ratios': [1, 1.6]})
ax = axes[0]
for k, s in enumerate(STATUSES):
    d = D[D.donor_status == s]
    ax.boxplot(d.age, positions=[k], widths=.5, showfliers=False, medianprops=dict(color=INK))
    jitter = np.linspace(-.15, .15, len(d))
    for (cid, r), j in zip(d.iterrows(), jitter):
        ax.scatter(k + j, r.age, color=STATUS_COLOR[s], marker='o' if r.sex == 'Female' else 's',
                   edgecolor='k', s=55, zorder=3)
ax.axhline(13, color=MUTED, ls='--', lw=1)
ax.set(xticks=range(3), xticklabels=STATUSES, ylabel='age (years)', title=f'subject age by status (KW p = {p:.3g})')
ax.scatter([], [], marker='o', c='w', edgecolor='k', label='Female'); ax.scatter([], [], marker='s', c='w', edgecolor='k', label='Male')
ax.legend(loc='upper left', bbox_to_anchor=(1.0, 1.0))
ax = axes[1]
o = D.sort_values('age')
ax.bar(range(len(o)), o.age, color=[STATUS_COLOR[s] for s in o.donor_status], edgecolor='k')
ax.set_xticks(range(len(o)), o.index, rotation=90)
ax.axhline(13, color=MUTED, ls='--', lw=1)
ax.set(ylabel='age (years)', title='subjects ordered by age (dashed: the 13-year age-group cut)')
for s in STATUSES: ax.bar(0, 0, color=STATUS_COLOR[s], label=s)
ax.legend(); plt.tight_layout(); plt.show()

# %% [markdown]
# ## 3. The Plot tab's age slider
#
# The slider runs from ⌊min age⌋ to ⌈max age⌉ over the served objects in 1-year steps and starts at
# the full range. An object is kept when its age is finite and inside the range. Below: the bounds,
# whether the default keeps every object, and how many objects and subjects each lower or upper slider
# position keeps.

# %%
age_obj = comp.age.astype(float)
lo, hi = np.floor(age_obj.min()), np.ceil(age_obj.max())
note('slider', 'slider bounds (years)', f'{lo:.0f} – {hi:.0f}')
check('slider', 'every served object has a finite age', int(np.isfinite(age_obj).sum()), np.isfinite(age_obj).all())
check('slider', 'the default range keeps every object', int(((age_obj >= lo) & (age_obj <= hi)).sum()),
      ((age_obj >= lo) & (age_obj <= hi)).all())
steps = np.arange(lo, hi + 1)
keep_lower = pd.DataFrame([dict(lower=a, objects=int((age_obj >= a).sum()), subjects=comp.case_id[age_obj >= a].nunique()) for a in steps])
keep_upper = pd.DataFrame([dict(upper=a, objects=int((age_obj <= a).sum()), subjects=comp.case_id[age_obj <= a].nunique()) for a in steps])
fig, axes = plt.subplots(1, 2, figsize=(14, 3.8))
for ax, t, col, lab in ((axes[0], keep_lower, 'lower', 'objects kept with the lower handle at x (upper at max)'),
                        (axes[1], keep_upper, 'upper', 'objects kept with the upper handle at x (lower at min)')):
    ax.step(t[col], t.objects, where='post', color=INK)
    ax2 = ax.twinx(); ax2.step(t[col], t.subjects, where='post', color=REF_COLOR); ax2.set_ylabel('subjects', color=REF_COLOR)
    ax2.grid(False); ax.set(xlabel='slider position (years)', ylabel='objects', title=lab)
plt.tight_layout(); plt.show()

# %% [markdown]
# ## 4. The clinical card's age Spearman
#
# The Plot tab's *Against a subject clinical value* card puts each subject's median of the selected
# measure (default: Beta-cell share of the object's intra cells, %) against age. Recomputed here from
# the app's own subject medians and the nPOD age.

# %%
med = pd.read_csv(TYP / 'types_donor_medians.csv', dtype={'case_id': str}).set_index('case_id')
app_cl = pd.read_csv(TYP / 'types_clinical_spearman.csv').set_index('column').loc['age']
rho, p_, n = spearman(dm.age_years_npod.reindex(med.index).values, med['median'].values)
check('clinical card', 'age Spearman ρ, p and n equal the app',
      f'ρ {rho:.4f} vs {app_cl.rho:.4f}; p {p_:.4g} vs {app_cl.p:.4g}; n {n}',
      np.isclose(rho, app_cl.rho) and np.isclose(p_, app_cl.p) and n == app_cl.n_donors)
fig, ax = plt.subplots(figsize=(7, 4.5))
t = med.join(dm.age_years_npod)
ax.errorbar(t.age_years_npod, t['median'], yerr=[t['median'] - t.q1, t.q3 - t['median']], fmt='none', ecolor='#9d9d9d')
ax.scatter(t.age_years_npod, t['median'], c=[STATUS_COLOR[s] for s in t.donor_status], marker='D', s=55, edgecolor='k', zorder=3)
ax.set(xlabel='age (years)', ylabel='subject median Beta share (%)', title=f'clinical card, age: ρ = {rho:.2f}, p = {p_:.3g}, n = {n}')
for s in STATUSES: ax.scatter([], [], c=STATUS_COLOR[s], marker='D', label=s)
ax.legend(); plt.tight_layout(); plt.show()

# %% [markdown]
# ## 5. Every per-subject served quantity against age
#
# One row per subject, assembled from the served files (each one validated in its own notebook):
#
# * object counts and densities — `endocrine_objects_by_donor.csv` (notebook 22);
# * eligible cells per mm² of tissue — `spatial/cell_distance.parquet` rows with
#   `edge_adjusted_physical_eligible`, over the same tissue area;
# * pooled composition of the subject's Islets and Clusters, intra and peri (0–20 µm), established
#   cell types only — the app's own *Composition by subject* table (notebook 22); peri shares are of the
#   peri cells that are not endocrine, as in the app;
# * the subject endpoint CHGA+ hormone-negative % as the app serves it (notebook 22); the served
#   unclassified % is a catch-all category and is left out;
# * workbook subject scores of the registered balanced pseudotime: the median of the fitted objects'
#   trajectory score (`median_score`, the objects' `pseudotime_raw`) and the object count; the
#   endocrine / immune half-score medians, median pseudotime and retained share where the served
#   workbook has them (listed below);
# * subject medians of object area (µm²) and intra-cell count over the objects the Plot tab keeps.
#
# Each panel: subjects coloured by status; the title gives Spearman ρ and p over all subjects.
# The table after the figure gives the same and the within-status ρ (n = 6–7 subjects per status).
#
# **Statistical approach.** The subject-age analysis is exploratory: no approved hypothesis plan names age as an
# endpoint. Each quantity is its own endpoint, tested on its own and reported with its exact p value and an effect
# size (Spearman ρ; for groups, the median difference and rank-biserial r). **p values are not adjusted across
# quantities.** Several quantities are not independent: the four intra endocrine shares share a denominator,
# Islet and Cluster densities move together, and the two CHGA+ hormone-negative measures overlap. Multiplicity
# is handled within an endpoint only: after a Kruskal–Wallis test across the three statuses, Dunn's pairwise
# tests are adjusted for their three comparisons (section 10). This follows the subject-level histology analyses in the
# reference papers (e.g. Richardson 2023, Campbell-Thompson 2021).
#
# *Sensitivity column.* `p_BH` gives the Benjamini–Hochberg adjustment over the distinct quantities in `BH_FAMILY` (12, or 11 when the served workbook has no retained share)
# : tissue area; Islets, Clusters and Singles per mm²; intra Beta, Alpha, Delta and CHGA+
# hormone-negative %; CHGA+ hormone-negative %; retained share (where served); median object area; median intra cells per
# object. It is shown for reference only (Melton 2025 reports both uncorrected and FDR marks) and is blank for
# the other quantities.

# %%
oc = pd.read_csv(DATA / 'endocrine_objects_by_donor.csv', dtype={'case_id': str}).set_index('case_id')
cells = duckdb.sql(f"""select case_id, count(*) n from '{DATA}/spatial/cell_distance.parquet'
                       where edge_adjusted_physical_eligible group by case_id""").df()
cells = cells.assign(case_id=cells.case_id.astype(str)).set_index('case_id').n
X = pd.DataFrame(index=dm.index)
X['tissue area (mm²)'] = oc.tissue_area_mm2
X['Islets per mm²'] = oc.islets_per_mm2
X['Clusters per mm²'] = oc.clusters_per_mm2
X['Singles per mm²'] = oc.singles_per_mm2
X['eligible cells per mm²'] = cells / oc.tissue_area_mm2
cc = pd.read_csv(REF / 'donor_composition_core.csv', dtype={'case_id': str})
cp = pd.read_csv(REF / 'donor_composition_peri.csv', dtype={'case_id': str})
for lab in ('Beta cell', 'Alpha cell', 'Delta cell', 'CHGA+ hormone-negative'):
    X[f'intra {lab} (%)'] = cc[cc.phenotype == lab].set_index('case_id').proportion
macro = [p for p in cc.phenotype.unique() if p.startswith('Macrophage')]
# Owner rule (app, 2026-12-08): peri endocrine cells are a proximity measure, not a cell type. The app's
# peri composition leaves them out of numerators and denominators (peri_endocrine_cells); the peri
# endocrine share is its own quantity here.
obj = comp[comp.object_class.isin(['Islet', 'EndocrineCluster'])]
sid = obj['Case ID'].astype(str)
peri_endo = (np.minimum(obj.peri_prop_All_endocrine_cells.fillna(0), 1) * obj.total_cells_peri.fillna(0)).groupby(sid).sum()
peri_all = obj.total_cells_peri.fillna(0).groupby(sid).sum()
peri_non_endo = cp.groupby('case_id').total_cells.first()
check('per-subject table', 'peri cells per subject − peri endocrine cells = the app\'s peri denominator', '',
      np.allclose((peri_all - peri_endo).reindex(peri_non_endo.index), peri_non_endo))
check('per-subject table', 'peri endocrine cells per subject = the app\'s peri_endocrine_cells', '',
      np.allclose(peri_endo.reindex(peri_non_endo.index), cp.groupby('case_id').peri_endocrine_cells.first()))
for lab, sel in (('CD8a Tcell', ['CD8a Tcell']), ('CD4 Tcell', ['CD4 Tcell']), ('macrophages', macro)):
    X[f'intra {lab} (%)'] = cc[cc.phenotype.isin(sel)].groupby('case_id').proportion.sum()
    X[f'peri {lab} (% of non-endocrine peri cells)'] = cp[cp.phenotype.isin(sel)].groupby('case_id').proportion.sum()
X['peri endocrine cells (% of peri cells; proximity)'] = 100 * peri_endo.reindex(peri_all.index) / peri_all
ep = pd.read_csv(TYP / 'types_workbook_endpoints.csv', dtype={'case_id': str})
X['CHGA+ hormone-negative (%)'] = ep[ep.endpoint == 'chga_hormone_negative'].set_index('case_id').percent
note('per-subject table', 'served subject endpoints left out of these comparisons (catch-all categories)',
     sorted(set(ep.endpoint) - {'chga_hormone_negative'}))
w = wb.set_index('case_id')
X['median trajectory score (workbook)'] = w.median_score
X['objects (workbook)'] = w.n_objects
for col, lab in (('median_pseudotime', 'median pseudotime'), ('median_score_endocrine', 'median endocrine score'),
                 ('median_score_immune', 'median immune score'), ('retained_share', 'retained share')):
    if col in w:
        X[lab] = w[col]
note('per-subject table', 'workbook subject-score columns not served by this release',
     [c for c in ('median_pseudotime', 'median_score_endocrine', 'median_score_immune', 'retained_share') if c not in w] or 'none')
X['median object area (µm²)'] = kept.groupby('case_id').islet_area_um2.median()
X['median intra cells per object'] = comp[comp.object_class.isin(['Islet', 'EndocrineCluster'])].groupby('case_id').total_cells_core.median()
X = X.astype(float)
BH_FAMILY = ['tissue area (mm²)', 'Islets per mm²', 'Clusters per mm²', 'Singles per mm²',
             'intra Beta cell (%)', 'intra Alpha cell (%)', 'intra Delta cell (%)',
             'intra CHGA+ hormone-negative (%)', 'CHGA+ hormone-negative (%)', 'retained share',
             'median object area (µm²)', 'median intra cells per object']
BH_FAMILY = [q for q in BH_FAMILY if q in X]   # 'retained share' exists only where the workbook serves it
from statsmodels.stats.multitest import multipletests
def bh(p):
    """BH-adjusted p over the BH_FAMILY entries of p (indexed by quantity); NaN outside the family."""
    out = pd.Series(np.nan, index=p.index)
    fam = [q for q in BH_FAMILY if q in p.index and pd.notna(p[q])]
    out[fam] = multipletests(p[fam].values, method='fdr_bh')[1]
    return out
check('BH family', 'every BH_FAMILY quantity is a column of the per-subject table', len(BH_FAMILY),
      all(q in X.columns for q in BH_FAMILY))
check('per-subject table', f'every quantity is defined for all {len(X)} subjects', int(X.notna().all().sum()), X.notna().all().all())
note('per-subject table', 'undefined (quantity: subjects)', {q: X.index[X[q].isna()].tolist() for q in X.columns if X[q].isna().any()})
X.insert(0, 'donor_status', dm.donor_status); X.insert(1, 'age', dm.age_years_npod)
show = X.loc[status_order(X.reset_index(), 'donor_status', 'case_id')]
display(show.round(3).rename(columns={'donor_status': 'subject_status'}))

Q = [c for c in X.columns if c not in ('donor_status', 'age')]
rows = []
for q in Q:
    r_all = spearman(X.age.values, X[q].values)
    row = dict(quantity=q, rho=r_all[0], p=r_all[1], n=r_all[2])
    for s in STATUSES:
        m = X.donor_status == s
        rs = spearman(X.age[m].values, X[q][m].values)
        row[f'rho {s}'], row[f'p {s}'] = rs[0], rs[1]
    rows.append(row)
S = pd.DataFrame(rows).set_index('quantity')
S.insert(2, 'p_BH', bh(S.p))
for st in STATUSES: S.insert(S.columns.get_loc(f'p {st}') + 1, f'p_BH {st}', bh(S[f'p {st}']))
S.insert(0, 'BH sensitivity set', S.index.isin(BH_FAMILY))
display(S.round(4))
note('per-subject table', 'quantities with all-subject Spearman p < 0.05 (unadjusted, of %d)' % len(S),
     S.index[S.p < 0.05].tolist())
for col in ['p_BH'] + [f'p_BH {st}' for st in STATUSES]:
    note('per-subject table', f'sensitivity only: Spearman {col} < 0.05 (BH over {len(BH_FAMILY)})', S.index[S[col] < 0.05].tolist())

ncol = 5; nrow = int(np.ceil(len(Q) / ncol))
fig, axes = plt.subplots(nrow, ncol, figsize=(4 * ncol, 3.3 * nrow)); axes = axes.ravel()
for ax, q in zip(axes, Q):
    for s in STATUSES:
        d = X[X.donor_status == s]
        ax.scatter(d.age, d[q], c=STATUS_COLOR[s], marker=STATUS_MARKER[s], s=40, edgecolor='k', label=s)
    ax.axvline(13, color=MUTED, ls=':', lw=1)
    r = S.loc[q]
    ax.set_title(f'{q}\nρ = {r.rho:.2f}, p = {r.p:.3g}', fontsize=9)
    ax.set_xlabel('age (years)', fontsize=8)
for ax in axes[len(Q):]: ax.axis('off')
axes[0].legend(fontsize=8)
plt.tight_layout(); plt.show()

# %% [markdown]
# ### Spearman ρ at a glance
#
# All-subject and within-status ρ for each quantity. Cells with p < 0.05 (unadjusted) are outlined.

# %%
R = S[['rho'] + [f'rho {s}' for s in STATUSES]]
P = S[['p'] + [f'p {s}' for s in STATUSES]].values
fig, ax = plt.subplots(figsize=(7.5, 0.36 * len(R) + 1.2))
im = ax.imshow(R.values, cmap='RdBu_r', vmin=-1, vmax=1, aspect='auto')
for i in range(R.shape[0]):
    for j in range(R.shape[1]):
        v = R.values[i, j]
        ax.text(j, i, '' if np.isnan(v) else f'{v:.2f}', ha='center', va='center', fontsize=8,
                color='w' if abs(v) > .6 else INK)
        if P[i, j] < 0.05:
            ax.add_patch(plt.Rectangle((j - .5, i - .5), 1, 1, fill=False, lw=1.6, ec=INK))
ax.set_xticks(range(R.shape[1]), ['all subjects', *[f'{s} only' for s in STATUSES]])
ax.set_yticks(range(R.shape[0]), R.index, fontsize=8); ax.grid(False)
plt.colorbar(im, ax=ax, label='Spearman ρ with age', shrink=.6)
ax.set_title('Spearman ρ with subject age (outlined: unadjusted p < 0.05)')
plt.tight_layout(); plt.show()

# %% [markdown]
# ### Age group (< 13 vs ≥ 13) within each status
#
# The stored age group splits the subjects 6 / 14. For each quantity, each subject's value grouped by
# status and age group (open marker: < 13). Counts per cell are in section 2.

# %%
fig, axes = plt.subplots(nrow, ncol, figsize=(4 * ncol, 3.1 * nrow)); axes = axes.ravel()
for ax, q in zip(axes, Q):
    for k, s in enumerate(STATUSES):
        for g, off, face in (('<13', -.15, 'w'), ('>=13', .15, None)):
            d = X[(X.donor_status == s) & (dm.age_group == g)]
            ax.scatter(np.full(len(d), k + off), d[q], s=36, edgecolor=STATUS_COLOR[s],
                       facecolor=face or STATUS_COLOR[s], marker=STATUS_MARKER[s], lw=1.4)
    ax.set_xticks(range(3), STATUSES); ax.set_title(q, fontsize=9)
for ax in axes[len(Q):]: ax.axis('off')
axes[0].scatter([], [], facecolor='w', edgecolor=INK, label='< 13 y'); axes[0].scatter([], [], c=INK, label='≥ 13 y')
axes[0].legend(fontsize=8); plt.tight_layout(); plt.show()

# %% [markdown]
# ## 6. Object-level distributions per subject, ordered by age
#
# The per-object values behind the subject medians: each subject's objects (Plot tab kept rows for the
# Beta share and object area; workbook fitted objects for the trajectory score), subjects ordered by
# age and coloured by status. Box = quartiles, whiskers 1.5 × IQR, outliers not drawn.

# %%
obj = pd.read_csv(DATA / 'workbook_object_scores.csv', dtype={'case_id': str})
obj = obj[obj.fitted.astype(str).str.upper().isin(['TRUE', '1'])]
order = dm.sort_values('age_years_npod').index.tolist()
panels = (('Beta share of intra cells (%) — Plot tab objects', kept, 'value'),
          ('object area (µm²) — Plot tab objects', kept, 'islet_area_um2'),
          ('trajectory score (pseudotime_raw) — workbook fitted objects', obj, 'pseudotime_raw'))
fig, axes = plt.subplots(len(panels), 1, figsize=(15, 3.4 * len(panels)), sharex=True)
for ax, (title, df, col) in zip(axes, panels):
    data = [df.loc[df.case_id == c, col].dropna().values for c in order]
    b = ax.boxplot(data, positions=range(len(order)), widths=.6, showfliers=False, patch_artist=True,
                   medianprops=dict(color=INK))
    for patch, c in zip(b['boxes'], order):
        patch.set_facecolor(STATUS_COLOR[dm.donor_status[c]]); patch.set_alpha(.55)
    ax.set_title(title, fontsize=10, pad=16)
    for i, c in enumerate(order):
        ax.text(i, 1.0, f'n={len(data[i])}', transform=ax.get_xaxis_transform(), ha='center', va='bottom', fontsize=7, color=MUTED)
axes[-1].set_xticks(range(len(order)), [f'{c}\n{dm.age_years_npod[c]:.1f} y' for c in order], fontsize=8)
for s in STATUSES: axes[0].bar(0, 0, color=STATUS_COLOR[s], alpha=.55, label=s)
axes[0].legend(loc='upper right', fontsize=8)
plt.tight_layout(); plt.show()
check('objects', 'fitted workbook objects per subject = workbook n_objects', '',
      (obj.groupby('case_id').size().reindex(w.index, fill_value=0) == w.n_objects).all())

# %% [markdown]
# ## 7. Young (≤ 4.22 y) vs older (≥ 14 y) subjects
#
# The subject ages fall in two groups with nothing between 4.22 and 14.00 years: six subjects aged 1.58–4.22
# (two per status) and fourteen aged 14.00–25.06 (ND 5, Aab+ 5, T1D 4). Sections 7–12 compare the two
# groups: overall, within each status, and the statuses within each age group. Measurements and
# statistics only.
#
# Tests: Mann–Whitney (Wilcoxon rank-sum, two-sided; exact when there are no ties, otherwise the normal
# approximation) for young vs older; Kruskal–Wallis for the three statuses. Effect size for young vs older:
# the difference of group medians (older − young) and the rank-biserial correlation
# r = 2U / (n_older · n_young) − 1 (+1: every older subject above every young subject). p values are not adjusted across
# quantities (section 5); `p_BH` is the 12-quantity sensitivity column. Within one status the groups are 2 vs 4–5 subjects, so the smallest attainable
# two-sided exact p is 2 / C(n, 2) (0.095 for 2 vs 5, 0.133 for 2 vs 4); those p values are shown with it.

# %%
from math import comb
from statsmodels.stats.multitest import multipletests
YOUNG_MAX, OLDER_MIN = 4.22, 14.0
dm['age_band'] = np.where(dm.age_years_npod <= YOUNG_MAX, 'young ≤4.22 y',
                          np.where(dm.age_years_npod >= OLDER_MIN, 'older ≥14 y', 'between'))
BANDS = ['young ≤4.22 y', 'older ≥14 y']
check('age groups', 'no subject between 4.22 and 14 years', int((dm.age_band == 'between').sum()), (dm.age_band != 'between').all())
check('age groups', 'the two groups = the stored age_group (<13 / >=13)', '',
      ((dm.age_band == BANDS[0]) == (dm.age_group == '<13')).all())
print('subjects by age group × status'); display(pd.crosstab(dm.age_band, dm.donor_status)[list(STATUSES)].loc[BANDS])
print(subject_view(dm.sort_values('age_years_npod')[['donor_status', 'age_years_npod', 'age_band', 'sex']]).to_string())

# %% [markdown]
# ## 8. Subject descriptors by age group
#
# nPOD clinical and anthropometric values per group and status (median [min–max]). HbA1c ≤ 0 is "not
# recorded". One row per age group × status (and all statuses): subjects, females, BMI, HbA1c, C-peptide,
# autoantibodies, height, weight, pancreas weight and T1D duration of the subjects in that row.

# %%
desc_cols = {'BMI': 'BMI', 'HbA1c (%)': 'HbA1c_percent', 'C-peptide (ng/mL)': 'C_peptide_ng_mL',
             'autoantibodies (n)': 'n_aab', 'height (cm)': 'height_cm', 'weight (kg)': 'weight_kg',
             'pancreas weight (g)': 'pancreas_weight_g', 'T1D duration (y)': 't1d_duration_years'}
rows = []
for b in BANDS:
    for s in (*STATUSES, 'all'):
        d = dm[(dm.age_band == b) & ((dm.donor_status == s) if s != 'all' else True)]
        row = {'age group': b, 'status': s, 'subjects': len(d), 'female': int((d.sex == 'Female').sum())}
        for lab, col in desc_cols.items():
            v = pd.to_numeric(d[col], errors='coerce')
            if col == 'HbA1c_percent': v = v.where(v > 0)
            v = v.dropna()
            row[lab] = f'{v.median():.3g} [{v.min():.3g}–{v.max():.3g}]' if len(v) else '—'
        rows.append(row)
display(pd.DataFrame(rows).set_index(['age group', 'status']))

# %% [markdown]
# ## 9. Per-subject served quantities: young vs older
#
# The section-5 table, plus the subject means of the Spatial tab's peri enrichment z for the immune
# phenotypes (cohort and own-tissue baselines; `export_spatial.R`, validated in notebook 32).

# %%
sp = pd.read_csv(app_reference('spatial') / 'sp_enrich_donor_values.csv', dtype={'case_id': str})
X2 = X.copy()
for lab in ('CD8a Tcell', 'CD4 Tcell', 'B cell', 'Macrophage_LGALS3+', 'Macrophage_LGALS3-'):
    for setting, name in (('peri_cohort', 'cohort'), ('peri_own', 'own tissue')):
        v = sp[(sp.setting == setting) & (sp.cell_type == lab)].set_index('case_id').value
        X2[f'peri z ({name}) {lab}'] = v
X2['age_band'] = dm.age_band
Q2 = [c for c in X2.columns if c not in ('donor_status', 'age', 'age_band')]

def mwu(a, b):
    """older a vs young b: U, p, method, rank-biserial r."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    a, b = a[np.isfinite(a)], b[np.isfinite(b)]
    if len(a) == 0 or len(b) == 0 or np.unique(np.r_[a, b]).size < 2: return np.nan, np.nan, '', np.nan
    ties = np.unique(np.r_[a, b]).size < len(a) + len(b)
    meth = 'asymptotic' if ties else 'exact'
    r = stats.mannwhitneyu(a, b, alternative='two-sided', method=meth)
    return r.statistic, r.pvalue, meth, 2 * r.statistic / (len(a) * len(b)) - 1

def compare(mask):
    out = []
    for q in Q2:
        a = X2.loc[mask & (X2.age_band == BANDS[1]), q]; b = X2.loc[mask & (X2.age_band == BANDS[0]), q]
        U, p, meth, rb = mwu(a, b)
        n1, n2 = a.notna().sum(), b.notna().sum()
        out.append(dict(quantity=q, n_young=n2, n_older=n1, median_young=b.median(), median_older=a.median(),
                        diff_older_minus_young=a.median() - b.median(), rank_biserial=rb, U=U, p=p, method=meth,
                        min_attainable_p=2 / comb(n1 + n2, n2) if n1 and n2 else np.nan))
    o = pd.DataFrame(out).set_index('quantity')
    o['p_BH'] = bh(o.p)
    o.insert(0, 'BH sensitivity set', o.index.isin(BH_FAMILY))
    return o

YO = {'all subjects': compare(pd.Series(True, index=X2.index))}
for s in STATUSES: YO[s] = compare(X2.donor_status == s)
print('young vs older, all subjects (6 vs 14)'); display(YO['all subjects'].round(4))
note('young vs older', 'all subjects: quantities with p < 0.05 / (sensitivity only) p_BH < 0.05',
     f"{YO['all subjects'].index[YO['all subjects'].p < .05].tolist()} / {YO['all subjects'].index[YO['all subjects'].p_BH < .05].tolist()}")
for s in STATUSES:
    print(f'young vs older within {s} ({int(YO[s].n_young.max())} vs {int(YO[s].n_older.max())})')
    display(YO[s][['BH sensitivity set', 'n_young', 'n_older', 'median_young', 'median_older', 'diff_older_minus_young', 'rank_biserial', 'p', 'p_BH', 'min_attainable_p']].round(4))
    note('young vs older', f'{s}: smallest attainable exact p', f"{YO[s].min_attainable_p.min():.3f}")

# %% [markdown]
# ### Rank-biserial r, young vs older
#
# +1: every older subject above every young subject; −1: every older subject below. Outlined: unadjusted p < 0.05
# (none is attainable within one status).

# %%
RB = pd.DataFrame({k: v.rank_biserial for k, v in YO.items()})
PP = pd.DataFrame({k: v.p for k, v in YO.items()})
fig, ax = plt.subplots(figsize=(7.5, 0.33 * len(RB) + 1.4))
im = ax.imshow(RB.values, cmap='RdBu_r', vmin=-1, vmax=1, aspect='auto')
for i in range(RB.shape[0]):
    for j in range(RB.shape[1]):
        v = RB.values[i, j]
        ax.text(j, i, '' if np.isnan(v) else f'{v:.2f}', ha='center', va='center', fontsize=7, color='w' if abs(v) > .6 else INK)
        if PP.values[i, j] < .05: ax.add_patch(plt.Rectangle((j - .5, i - .5), 1, 1, fill=False, lw=1.6, ec=INK))
ax.set_xticks(range(RB.shape[1]), ['all subjects\n6 vs 14', 'ND\n2 vs 5', 'Aab+\n2 vs 5', 'T1D\n2 vs 4'])
ax.set_yticks(range(RB.shape[0]), RB.index, fontsize=7); ax.grid(False)
plt.colorbar(im, ax=ax, label='rank-biserial r (older vs young)', shrink=.5)
ax.set_title('older (≥14 y) vs young (≤4.22 y) subjects')
plt.tight_layout(); plt.show()

# %% [markdown]
# ### Each quantity by status and age group
#
# Every subject (open = young, filled = older), the group medians as bars, and the young-vs-older p over all
# subjects in the panel title.

# %%
nc = 6; nr = int(np.ceil(len(Q2) / nc))
fig, axes = plt.subplots(nr, nc, figsize=(3.6 * nc, 3.0 * nr)); axes = axes.ravel()
for ax, q in zip(axes, Q2):
    for k, s in enumerate(STATUSES):
        for b, off in ((BANDS[0], -.18), (BANDS[1], .18)):
            d = X2[(X2.donor_status == s) & (X2.age_band == b)][q]
            young = b == BANDS[0]
            ax.hlines(d.median(), k + off - .14, k + off + .14, color=STATUS_COLOR[s], lw=2)
            ax.scatter(np.full(len(d), k + off), d, s=30, marker=STATUS_MARKER[s], lw=1.3,
                       edgecolor=STATUS_COLOR[s], facecolor='w' if young else STATUS_COLOR[s], zorder=3)
    r = YO['all subjects'].loc[q]
    ax.set_xticks(range(3), STATUSES, fontsize=8)
    ax.set_title(f'{q}\nyoung vs older p = {r.p:.3g}', fontsize=8)
for ax in axes[len(Q2):]: ax.axis('off')
axes[0].scatter([], [], facecolor='w', edgecolor=INK, label='≤4.22 y'); axes[0].scatter([], [], c=INK, label='≥14 y')
axes[0].legend(fontsize=7, loc='best'); plt.tight_layout(); plt.show()

# %% [markdown]
# ## 10. Statuses within each age group
#
# Kruskal–Wallis across ND / Aab+ / T1D on the subject values, separately in the older group (5 / 5 / 4) and,
# for reference, the young group (2 / 2 / 2), and over all subjects. p values are unadjusted across quantities;
# `p_BH` columns are the 12-quantity sensitivity check. Section 10b follows each test with Dunn's pairwise tests.

# %%
def kw(mask):
    res = {}
    for q in Q2:
        g = [X2.loc[mask & (X2.donor_status == s), q].dropna() for s in STATUSES]
        res[q] = stats.kruskal(*g).pvalue if all(len(x) for x in g) and np.unique(np.concatenate(g)).size > 1 else np.nan
    return pd.Series(res)
KW = pd.DataFrame({'all subjects (7/7/6)': kw(pd.Series(True, index=X2.index)),
                   'older ≥14 y (5/5/4)': kw(X2.age_band == BANDS[1]),
                   'young ≤4.22 y (2/2/2)': kw(X2.age_band == BANDS[0])})
for c in list(KW.columns): KW[c + ' p_BH'] = bh(KW[c])
KW.insert(0, 'BH sensitivity set', KW.index.isin(BH_FAMILY))
display(KW.round(4))
for c in [c for c in KW.columns if c != 'BH sensitivity set' and not c.endswith('p_BH')]:
    note('statuses', f'KW p < 0.05, {c}', KW.index[KW[c] < .05].tolist())
    note('statuses', f'sensitivity only: KW p_BH < 0.05 (BH over {len(BH_FAMILY)}), {c}', KW.index[KW[c + ' p_BH'] < .05].tolist())

# %% [markdown]
# ### 10b. Dunn's pairwise tests after Kruskal–Wallis
#
# For each quantity, Dunn's test compares ND vs Aab+, ND vs T1D and Aab+ vs T1D. It uses the ranks of all
# subjects in the comparison and a tie-corrected variance. Its p values are adjusted for the three pairwise
# comparisons of that quantity: Dunn's correction, p × 3 capped at 1, as GraphPad Prism's "Dunn's multiple
# comparisons test" does. Shown for all subjects (7/7/6) and the older group (5/5/4). The young group (2/2/2) is
# too small for a pairwise rank test. Each row also gives the Kruskal–Wallis p.
# Check: with only two groups, Dunn's z² equals the tie-corrected Kruskal–Wallis H.

# %%
PAIRS = [('ND', 'Aab+'), ('ND', 'T1D'), ('Aab+', 'T1D')]
def dunn(values, groups):
    """Dunn's z and two-sided p for each pair in PAIRS (pooled ranks, tie-corrected variance)."""
    v = pd.Series(values, dtype=float); g = pd.Series(groups)
    ok = v.notna().values; v, g = v[ok].reset_index(drop=True), g[ok].reset_index(drop=True)
    r = pd.Series(stats.rankdata(v.values), index=v.index); N = len(v)
    t = np.unique(v.values, return_counts=True)[1]
    var = N * (N + 1) / 12 - (t ** 3 - t).sum() / (12 * (N - 1))
    out = {}
    for a, b in PAIRS:
        ra, rb_ = r[g == a], r[g == b]
        if len(ra) == 0 or len(rb_) == 0: continue
        z = (ra.mean() - rb_.mean()) / np.sqrt(var * (1 / len(ra) + 1 / len(rb_)))
        out[(a, b)] = (z, 2 * stats.norm.sf(abs(z)))
    return out

# Identity check on every quantity: two groups only (ND vs T1D, all subjects).
dev = []
for q in Q2:
    m = X2.donor_status.isin(['ND', 'T1D'])
    z, _ = dunn(X2.loc[m, q].values, X2.loc[m, 'donor_status'].values)[('ND', 'T1D')]
    H = stats.kruskal(*[X2.loc[X2.donor_status == s, q].dropna() for s in ('ND', 'T1D')]).statistic
    dev.append(abs(z ** 2 - H))
check('Dunn', "two-group Dunn z² = tie-corrected Kruskal–Wallis H (all quantities)", f'max |Δ| {max(dev):.1e}', max(dev) < 1e-9)

rows = []
for label, mask in (('all subjects (7/7/6)', pd.Series(True, index=X2.index)), ('older ≥14 y (5/5/4)', X2.age_band == BANDS[1])):
    for q in Q2:
        d = X2[mask]
        res = dunn(d[q].values, d.donor_status.values)
        for (a, b), (z, p) in res.items():
            rows.append(dict(group=label, quantity=q, comparison=f'{a} vs {b}', z=z, p=p, p_dunn=min(1.0, 3 * p),
                             KW_p=KW.loc[q, label]))
DUNN = pd.DataFrame(rows)
DW = DUNN.pivot_table(index=['group', 'quantity'], columns='comparison', values='p_dunn', sort=False)[[f'{a} vs {b}' for a, b in PAIRS]]
DW.insert(0, 'KW p', DUNN.groupby(['group', 'quantity'], sort=False).KW_p.first())
print("Dunn's adjusted p (× 3) per pair, with the Kruskal–Wallis p"); display(DW.round(4))
for label in DUNN.group.unique():
    h = DUNN[(DUNN.group == label) & (DUNN.p_dunn < .05)]
    note('Dunn', f"{label}: pairs with Dunn-adjusted p < 0.05", [f'{r.quantity}: {r.comparison} ({r.p_dunn:.3g})' for r in h.itertuples()])

# %% [markdown]
# ## 11. Objects pooled by age group and status
#
# Object-level distributions behind the subject values (objects are not independent: they are nested in subjects,
# so no test is run on them). Cumulative distributions of the Beta share and the object area (Plot tab objects),
# the trajectory score (workbook fitted objects), per status, young dashed and older solid. Legends give
# objects and subjects.

# %%
kept['age_band'] = kept.case_id.map(dm.age_band); obj['age_band'] = obj.case_id.map(dm.age_band)
panels = (('Beta share of intra cells (%)', kept, 'value'), ('object area (µm²)', kept, 'islet_area_um2'),
          ('trajectory score (pseudotime_raw)', obj, 'pseudotime_raw'))
fig, axes = plt.subplots(len(panels), 3, figsize=(16, 3.6 * len(panels)))
for i, (lab, df, col) in enumerate(panels):
    for j, s in enumerate(STATUSES):
        ax = axes[i, j]
        for b, ls in ((BANDS[0], '--'), (BANDS[1], '-')):
            d = df[(df.donor_status == s) & (df.age_band == b)]
            v = np.sort(d[col].dropna().values)
            ax.step(v, np.arange(1, len(v) + 1) / len(v), where='post', ls=ls, color=STATUS_COLOR[s], lw=1.8,
                    label=f'{b}: {len(v)} objects, {d.case_id.nunique()} subjects')
        if col == 'islet_area_um2': ax.set_xscale('log')
        ax.set(title=f'{s}', xlabel=lab, ylabel='cumulative fraction of objects'); ax.legend(fontsize=7, loc='lower right')
plt.tight_layout(); plt.show()

# %% [markdown]
# ## 12. Pooled composition and Leiden membership by age group
#
# (a) Intra and peri composition of each status × age group, one panel per established cell type on its
# own y-scale, so rare types are as readable as the major ones. Bar = pooled share: the group's cells of that
# type / all the group's cells in the region (the app's *Composition by subject* counts, pooled; peri cells
# less the peri endocrine cells, as in the app). Points = each subject's own share. Open bars and open points
# = young (≤ 4.22 y); filled = older (≥ 14 y). Cells with a catch-all label stay in the denominator and are
# not drawn.
# (b) Each Leiden cluster's share of objects from young subjects, against the young subjects' share of all
# clustered objects (dashed line), per status.

# %%
TEXT = dict(pd.read_csv(app_reference('spatial') / 'sp_phenotype_text.csv').values)
text_of = lambda p: TEXT.get(p, p)
ENDO_FIRST = ['Beta cell', 'Alpha cell', 'Delta cell', 'CHGA+ hormone-negative']
for region, f in (('intra', 'donor_composition_core.csv'), ('peri (0–20 µm)', 'donor_composition_peri.csv')):
    t = pd.read_csv(REF / f, dtype={'case_id': str})
    t['age_band'] = t.case_id.map(dm.age_band)
    subjects = t.drop_duplicates('case_id').set_index('case_id')[['donor_status', 'age_band', 'total_cells']]
    D = t.pivot_table(index='case_id', columns='phenotype', values='cells', aggfunc='sum', fill_value=0)
    Da = D.div(subjects.total_cells, axis=0) * 100
    check('composition panels', f'{region}: app per-subject proportions recomputed from cells', '',
          np.allclose(Da.stack().reindex(pd.MultiIndex.from_frame(t[['case_id', 'phenotype']])).values, t.proportion.values))
    check('composition panels', f'{region}: every cell type drawn is an established type', '', is_established(D.columns).all())
    if region.startswith('peri'):
        check('composition panels', 'peri: no endocrine type in the peri composition (app)', '', not set(ENDOCRINE_TYPES) & set(D.columns))
    denom = subjects.total_cells.copy()
    Dp = D.div(denom, axis=0) * 100                                     # each subject's share (%)
    G = D.groupby([subjects.donor_status, subjects.age_band]).sum()
    Pp = G.div(denom.groupby([subjects.donor_status, subjects.age_band]).sum(), axis=0) * 100   # pooled share (%)
    others = [c for c in Pp.mean().sort_values(ascending=False).index if c not in ENDO_FIRST]
    order = [c for c in ENDO_FIRST if c in Pp] + others
    nc = 5; nr = int(np.ceil(len(order) / nc))
    fig, axes = plt.subplots(nr, nc, figsize=(3.7 * nc, 2.9 * nr)); axes = axes.ravel()
    for ax, ph in zip(axes, order):
        for k, st in enumerate(STATUSES):
            for b, off in ((BANDS[0], -.19), (BANDS[1], .19)):
                young = b == BANDS[0]
                v = Pp[ph].get((st, b), np.nan)
                ax.bar(k + off, v, width=.36, color='w' if young else STATUS_COLOR[st], edgecolor=STATUS_COLOR[st], lw=1.4,
                       alpha=1 if young else .55)
                dv = Dp.loc[subjects[(subjects.donor_status == st) & (subjects.age_band == b)].index, ph]
                ax.scatter(np.full(len(dv), k + off), dv, s=14, zorder=3, marker=STATUS_MARKER[st], lw=.8,
                           facecolor='w' if young else STATUS_COLOR[st], edgecolor=INK if not young else STATUS_COLOR[st])
        ax.set_xticks(range(3), STATUSES, fontsize=8)
        ax.set_title(text_of(ph), fontsize=9); ax.set_ylim(bottom=0)
        ax.tick_params(axis='y', labelsize=7)
    for ax in axes[len(order):]: ax.axis('off')
    for i in range(0, len(axes), nc): axes[i].set_ylabel(f'% of {region.split()[0]} cells' + (' (non-endocrine)' if region.startswith('peri') else ''), fontsize=8)
    from matplotlib.patches import Patch
    fig.legend(handles=[Patch(facecolor='w', edgecolor=INK, label='young ≤4.22 y (2 subjects per status)'),
                        Patch(facecolor=MUTED, edgecolor=INK, label='older ≥14 y (5 / 5 / 4 subjects)')],
               loc='upper right', ncol=2, fontsize=8, frameon=False)
    fig.suptitle(f'{region} composition by status × age group (bar: pooled share; points: subjects; each panel on its own scale'
                 + ('; peri endocrine cells left out, shown below' if region.startswith('peri') else '') + ')',
                 fontsize=11, x=.02, ha='left')
    plt.tight_layout(rect=(0, 0, 1, .97)); plt.show()

# peri endocrine cells: proximity to other endocrine objects (not a cell type), by status × age group
pe_d = 100 * peri_endo.reindex(peri_all.index) / peri_all
fig, ax = plt.subplots(figsize=(6.5, 3.4))
for k, st in enumerate(STATUSES):
    for b, off in ((BANDS[0], -.19), (BANDS[1], .19)):
        young = b == BANDS[0]; ids = dm.index[(dm.donor_status == st) & (dm.age_band == b)]
        pooled = 100 * peri_endo.reindex(ids).sum() / peri_all.reindex(ids).sum()
        ax.bar(k + off, pooled, width=.36, color='w' if young else STATUS_COLOR[st], edgecolor=STATUS_COLOR[st], lw=1.4, alpha=1 if young else .55)
        ax.scatter(np.full(len(ids), k + off), pe_d.reindex(ids), s=16, zorder=3, marker=STATUS_MARKER[st],
                   facecolor='w' if young else STATUS_COLOR[st], edgecolor=INK if not young else STATUS_COLOR[st])
ax.set_xticks(range(3), STATUSES); ax.set_ylabel('% of peri cells'); ax.set_ylim(bottom=0)
ax.set_title(PERI_ENDOCRINE_TITLE, fontsize=9)
fig.legend(handles=[Patch(facecolor='w', edgecolor=INK, label='young ≤4.22 y'), Patch(facecolor=MUTED, edgecolor=INK, label='older ≥14 y')],
           loc='upper right', ncol=2, fontsize=8, frameon=False)
plt.tight_layout(rect=(0, 0, 1, .9)); plt.show()

U = pd.read_csv(app_reference('spatial') / 'sp_umap_rows.csv', dtype={'Case ID': str, 'workbook_leiden': str})
U['age_band'] = U['Case ID'].map(dm.age_band)
fig, axes = plt.subplots(1, 3, figsize=(18, 4), sharey=True)
for ax, s in zip(axes, STATUSES):
    d = U[U['Donor Status'] == s]
    tab = pd.crosstab(d.workbook_leiden.astype(int), d.age_band).reindex(columns=BANDS, fill_value=0)
    share = tab[BANDS[0]] / tab.sum(axis=1)
    base = (d.age_band == BANDS[0]).mean()
    ax.bar(share.index.astype(str), share, color=STATUS_COLOR[s], alpha=.8)
    for k, (cl, n) in enumerate(tab.sum(axis=1).items()): ax.text(k, 1.01, str(n), ha='center', fontsize=6)
    ax.axhline(base, ls='--', color=INK, lw=1)
    ax.set(title=f'{s}: share of each cluster\'s objects from young subjects (dashed: {base:.2f} overall)',
           xlabel='final Leiden cluster', ylim=(0, 1.08))
    ax.title.set_fontsize(9)
axes[0].set_ylabel('share from subjects ≤4.22 y'); plt.tight_layout(); plt.show()
LM = pd.crosstab([U['Donor Status'], U.age_band], U.workbook_leiden.astype(int)).reindex([(s, b) for s in STATUSES for b in BANDS])
print('clustered objects by status × age group × final Leiden cluster'); display(LM)

# %%
summarize_checks('50 · subject age')
