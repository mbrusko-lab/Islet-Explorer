# %% [markdown]
# # 10 · Trajectory tab: the registered pseudotime as the app loads it
#
# The Trajectory tab runs no live engine on this release. It reads the registered fit
# (`workbook_object_scores.csv`, `workbook_donor_scores.csv`, `workbook_ready.json`) and stops
# the app if any of its load checks fails (`R/workbook_analysis.R:219-296`). This notebook
# repeats those load checks one by one, with a plot of each, and then reproduces the
# numeric outputs that come straight from the registered tables:
#
# * the status line above the scatter (`traj_status`),
# * the **Pseudotime by subject** box plot,
# * the registered feature tests (the "Download feature tests CSV" button under the scatter),
#   results that the release does not let anyone recompute.
#
# Served trajectory: the registered ND-referenced balanced pseudotime of generation 9,
# 1,876 of the 3,713 eligible objects (those with at least one typed intra β cell) from 19
# subjects, each subject 1/19 of the axis.
#
# How the producer computed the score from cell counts is reproduced step by step in
# `../balanced_pseudotime_walkthrough.ipynb` (method `nd_reference_balanced_percentile`).
# This notebook starts from what the app is served.
#
# Reported measurements only; the ordering is cross-sectional and its direction is set by
# definition.

# %%
import sys; sys.path.insert(0, '.')
from pubapp_common import *
from scipy import stats
ready = json.loads((DATA / 'workbook_ready.json').read_text())
obj_all = pd.read_csv(DATA / 'workbook_object_scores.csv', low_memory=False)
donors_reg = pd.read_csv(DATA / 'workbook_donor_scores.csv')
obj_all['fitted'] = obj_all.fitted.astype(str).str.lower().eq('true')
obj = obj_all[obj_all.fitted].copy()
obj['case_id'] = obj.case_id.astype(str)
donors_reg['case_id'] = donors_reg.case_id.astype(str)
print('method:', ready['method'], '| guards passed:', ready['guards_passed'])
print(len(obj_all), 'composition objects;', len(obj), 'fitted')

# %% [markdown]
# ## 1. File hashes
#
# The app compares each `workbook_*.csv` with `manifest.json` and with `workbook_ready.json$files`.

# %%
man = release_manifest()
for name, sha in ready['files'].items():
    got = file_hash(DATA / name)
    art = man['artifacts'].get(name.replace('.csv', ''), {})
    check('hashes', f'{name} = ready.files = manifest', got[:12],
          got == sha and art.get('sha256', got) == got)

# %% [markdown]
# ## 2. Method, guards and inputs

# %%
check('method', 'method id', ready['method'], ready['method'] == 'nd_reference_balanced_percentile')
check('method', 'all registration guards passed', ready['guards_passed'], ready['guards_passed'] is True)
check('method', 'no root fields (root-based fits retired)', [k for k in ready if k.startswith('root')],
      not any(k.startswith('root') for k in ready))
inputs = pd.DataFrame(ready['inputs'])
check('method', 'nine score inputs, four endocrine and five immune', inputs.half.value_counts().to_dict(),
      len(inputs) == 9 and (inputs.half == 'endocrine').sum() == 4)
display(inputs)
guards = pd.json_normalize(ready['guards']) if isinstance(ready['guards'], list) else pd.DataFrame([ready['guards']])
display(guards.T.head(40))

# %% [markdown]
# ## 3. Subject weights
#
# Each subject carries 1/n of the axis (n = subjects with a fitted object; 19 here): every
# fitted object of a subject has the same weight (`donor_weight`) and a subject's weights sum
# to 1/n.

# %%
wsum = obj.groupby('case_id').donor_weight.agg(['sum', 'nunique', 'size'])
n_d = obj.case_id.nunique()
check('weights', 'one weight value per subject', int(wsum['nunique'].max()), (wsum['nunique'] == 1).all())
check('weights', 'every subject sums to 1/n subjects', float((wsum['sum'] - 1 / n_d).abs().max()),
      np.allclose(wsum['sum'], 1 / n_d, atol=1e-12))
STATUS_OF = obj.groupby('case_id').donor_status.first().to_dict()
ORDER = sorted(STATUS_OF, key=lambda d: (STATUSES.index(STATUS_OF[d]), int(d)))
wsum = wsum.loc[ORDER]
fig, axes = plt.subplots(1, 2, figsize=(13, 3.6))
cols = [STATUS_COLOR[STATUS_OF[d]] for d in ORDER]
axes[0].bar(range(n_d), wsum['size'], color=cols)
axes[0].set(title='fitted objects per subject', ylabel='objects', xticks=range(n_d))
axes[0].set_xticklabels(ORDER, rotation=90)
axes[1].bar(range(n_d), wsum['sum'], color=cols); axes[1].axhline(1 / n_d, color=INK, ls='--', lw=1)
axes[1].set(title=f'sum of subject weights (dashed: 1/{n_d})', xticks=range(n_d), ylim=(0, 1.3 / n_d))
axes[1].set_xticklabels(ORDER, rotation=90)
plt.tight_layout(); plt.show()

# %% [markdown]
# ## 4. Score and percentile
#
# * `pseudotime_raw` (the score) is the mean of the endocrine and immune half-scores, rounded
#   to 9 decimals.
# * `pseudotime_rank` (the percentile on the x axis) is the subject-weighted mid-rank
#   percentile of the score: the weight of the objects with a smaller score plus half the
#   weight of the objects with the same score.

# %%
raw = np.round((obj.score_endocrine + obj.score_immune) / 2, 9)
check('score', 'pseudotime_raw = round(mean of half-scores, 9)', float((raw - obj.pseudotime_raw).abs().max()),
      np.allclose(raw, obj.pseudotime_raw, atol=1e-12))

def weighted_percentile(score, weight):
    u, level = np.unique(score, return_inverse=True)
    tied = np.bincount(level, weights=weight)
    return (np.cumsum(tied) - tied / 2)[level]

pct = weighted_percentile(obj.pseudotime_raw.to_numpy(), obj.donor_weight.to_numpy())
resid = pct - obj.pseudotime_rank.to_numpy()
check('score', 'pseudotime_rank = subject-weighted mid-rank percentile', float(np.abs(resid).max()),
      np.abs(resid).max() <= 1e-9 * 1.001)
ties = obj.pseudotime_raw.duplicated(keep=False).sum()
note('score', 'objects sharing a score with another object', int(ties))

fig, axes = plt.subplots(1, 3, figsize=(15, 4))
for s in STATUSES:
    m = obj.donor_status == s
    axes[0].scatter(obj.score_endocrine[m], obj.score_immune[m], s=6, alpha=.5, color=STATUS_COLOR[s], label=s)
axes[0].set(xlabel='endocrine half-score', ylabel='immune half-score', title='the two half-scores')
axes[0].legend()
o = np.argsort(obj.pseudotime_raw.to_numpy())
axes[1].plot(obj.pseudotime_raw.to_numpy()[o], obj.pseudotime_rank.to_numpy()[o], color=INK)
axes[1].set(xlabel='score (0 = ND mean)', ylabel='registered percentile', title='percentile is monotone in the score')
axes[2].scatter(obj.pseudotime_rank, resid, s=4, color=INK)
axes[2].set(xlabel='registered percentile', ylabel='recomputed − registered', title='percentile residual')
plt.tight_layout(); plt.show()
check('score', 'percentile strictly increasing in the score', 'monotone',
      np.all(np.diff(obj.pseudotime_rank.to_numpy()[o]) >= -1e-12))

# %% [markdown]
# ## 5. Endocrine fractions and objects
#
# The app checks `frac_beta = n_intra_beta / n_typed_intra_endocrine` and that each object's
# four endocrine fractions sum to 1.

# %%
fr = obj[['frac_alpha', 'frac_beta', 'frac_delta', 'frac_chga']]
check('fractions', 'four endocrine fractions sum to 1', float((fr.sum(1) - 1).abs().max()), np.allclose(fr.sum(1), 1))
check('fractions', 'frac_beta = n_intra_beta / n_typed_intra_endocrine',
      float((obj.frac_beta - obj.n_intra_beta / obj.n_typed_intra_endocrine).abs().max()),
      np.allclose(obj.frac_beta, obj.n_intra_beta / obj.n_typed_intra_endocrine))
check('fractions', 'every fitted object has an intra β cell', int(obj.n_intra_beta.min()), obj.n_intra_beta.min() >= 1)
check('objects', 'fitted objects by state = ready.fitted_by_status', obj.donor_status.value_counts().to_dict(),
      obj.donor_status.value_counts().to_dict() == ready['fitted_by_status'])
check('objects', 'composition objects = ready.n_composition_objects', len(obj_all), len(obj_all) == ready['n_composition_objects'])
note('objects', 'reasons objects are not fitted', obj_all.loc[~obj_all.fitted, 'reason'].value_counts().to_dict())

fig, axes = plt.subplots(1, 3, figsize=(15, 3.8))
for s in STATUSES:
    m = obj.donor_status == s
    axes[0].hist(obj.frac_beta[m], bins=np.linspace(0, 1, 21), alpha=.55, color=STATUS_COLOR[s], label=s, density=True)
    axes[1].hist(np.log10(obj.n_typed_intra_endocrine[m]), bins=30, alpha=.55, color=STATUS_COLOR[s], label=s, density=True)
axes[0].set(xlabel='β share of typed intra endocrine cells', ylabel='density', title='β share, fitted objects'); axes[0].legend()
axes[1].set(xlabel='log10 typed intra endocrine cells', title='object size, fitted objects')
flags = obj[['one_cell_shift', 'few_endocrine_cells', 'outside_nd_size_range']]
axes[2].hist(flags.one_cell_shift, bins=40, color=INK)
axes[2].set(xlabel='largest one-cell shift (percentile units)', title='hover flag: one-cell shift')
plt.tight_layout(); plt.show()
note('flags', 'objects with 1–2 intra endocrine cells', int(obj.few_endocrine_cells.astype(str).str.lower().eq('true').sum()))
note('flags', 'objects outside the ND size range', int(obj.outside_nd_size_range.astype(str).str.lower().eq('true').sum()))

# %% [markdown]
# ## 6. Status line (`traj_status`)
#
# The app prints: eligible objects (`ready$n_composition_objects`) | objects on the axis
# (finite registered pseudotime among the H5AD objects) | subjects, each 1/n of the axis.

# %%
import anndata
ad = anndata.read_h5ad(DATA / 'adata_ins_root.h5ad', backed='r')
obs = ad.obs[['combined_islet_id', 'qupath_object_id']].copy()
obj['islet_id'] = obj.case_id + '_' + obj.object_key
m = obs.merge(obj[['islet_id', 'object_uuid']], left_on='combined_islet_id', right_on='islet_id', how='inner')
check('status line', 'every registered object is among the H5AD objects', len(m), len(m) == len(obj))
check('status line', 'H5AD qupath_object_id = registered object_uuid', 'all matched rows',
      (m.qupath_object_id.astype(str) == m.object_uuid.astype(str)).all())
expected = (f"{ready['n_composition_objects']:,} eligible objects | {len(m):,} on the axis "
            f"(at least one typed intra β cell) | {n_d} subjects, each 1/{n_d} of the axis")
ref = app_reference('trajectory')
app_text = (ref / 'traj_texts.txt').read_text()
print(expected)
check('status line', 'recomputed text appears in the app output', 'match', expected in app_text)

# %% [markdown]
# ## 7. Pseudotime by subject
#
# One box per subject over its fitted objects' percentiles. Quartiles and whiskers are drawn by
# plotly.js in the browser; here they are numpy linear quartiles. The overlaid marker is the
# registered subject median, and the tick label carries the share of the subject's composition
# objects that are on the axis.

# %%
per = obj.groupby('case_id').pseudotime_rank.agg(n='size', median='median', q25=lambda v: v.quantile(.25),
                                                q75=lambda v: v.quantile(.75))
dr = donors_reg.set_index('case_id').loc[per.index]
check('subjects', 'n_objects per subject = registered', int((per.n - dr.n_objects).abs().sum()), (per.n == dr.n_objects).all())
check('subjects', 'median percentile per subject = registered', float((per['median'] - dr.median_pseudotime).abs().max()),
      np.allclose(per['median'], dr.median_pseudotime, atol=1e-12))
check('subjects', 'q25/q75 per subject = registered', float(max((per.q25 - dr.q25_pseudotime).abs().max(),
      (per.q75 - dr.q75_pseudotime).abs().max())),
      np.allclose(per.q25, dr.q25_pseudotime, atol=1e-9) and np.allclose(per.q75, dr.q75_pseudotime, atol=1e-9))
comp_n = obj_all.assign(case_id=obj_all.case_id.astype(str)).groupby('case_id').size()
share = per.n / comp_n.loc[per.index]
check('subjects', 'retained_share = fitted / composition objects', float((share - dr.retained_share).abs().max()),
      np.allclose(share, dr.retained_share))
sc = obj.groupby('case_id').pseudotime_raw.median()
check('subjects', 'median score per subject = registered', float((sc - dr.median_score).abs().max()),
      np.allclose(sc, dr.median_score, atol=1e-9))

fig, ax = plt.subplots(figsize=(13, 4.3))
data = [obj.loc[obj.case_id == d, 'pseudotime_rank'] for d in ORDER]
bp = ax.boxplot(data, positions=range(n_d), widths=.6, patch_artist=True, showfliers=False)
for patch, d in zip(bp['boxes'], ORDER):
    patch.set(facecolor=STATUS_COLOR[STATUS_OF[d]] + '44', edgecolor=STATUS_COLOR[STATUS_OF[d]])
ax.scatter(range(n_d), donors_reg.set_index('case_id').loc[ORDER, 'median_pseudotime'], marker='D', color=INK, zorder=3,
           label='registered subject median')
ax.set_xticks(range(n_d), [f'{d}\n{round(100 * share[d])}%' for d in ORDER])
ax.set(ylim=(0, 1), ylabel='pseudotime (subject-balanced percentile)', title='Pseudotime by subject (fitted objects)')
ax.legend(loc='upper left'); plt.show()


# %% [markdown]
# ## 8. Registered feature tests (the feature tests CSV)
#
# The Y axis offers the cell-type ratio (default) and marker expression; neither is tested
# against the score, and the line under the scatter says so. The "Download feature tests CSV"
# button under the scatter writes `ready$feature_results`. Within each subject with at least
# 15 objects (5 with the class present), the producer computed the partial correlation of the
# class fraction's size-matched normal score with the score, controlling for log cell count
# and log intra area. Across subjects it applied a Wilcoxon signed-rank test and
# Benjamini–Hochberg over the estimable features. The per-subject correlations are not in the
# release, so the tests cannot be recomputed here. The plot shows what the CSV reports, and
# the BH step is re-applied to the registered p values. Every tested class is an established
# cell type.

# %%
fres = pd.DataFrame(ready['feature_results'])
est = fres[fres.estimable.astype(bool)].copy()
from statsmodels.stats.multitest import multipletests
q = multipletests(est.p_value, method='fdr_bh')[1]
check('feature tests', 'BH q recomputed from the registered p values', float(np.abs(q - est.q_value).max()),
      np.allclose(q, est.q_value, atol=1e-12))
note('feature tests', 'features not estimable', fres.loc[~fres.estimable.astype(bool), 'feature'].tolist())
tested = fres.feature.str.replace(r' \[[^]]+\]$', '', regex=True)
check('feature tests', 'every tested class is an established cell type', sorted(set(tested[~is_established(tested)])),
      is_established(tested).all())
est = est.sort_values('median_partial_r')
fig, axes = plt.subplots(1, 2, figsize=(14, .28 * len(est) + 1.5), sharey=True)
y = np.arange(len(est))
axes[0].barh(y, est.median_partial_r, color=['#b2182b' if v > 0 else '#2166ac' for v in est.median_partial_r])
axes[0].set(yticks=y, yticklabels=est.feature, xlabel='median within-subject partial r', title='registered effect')
axes[0].axvline(0, color=INK, lw=.8)
axes[1].scatter(-np.log10(est.p_value), y, color=INK, label='p')
axes[1].scatter(-np.log10(est.q_value), y, marker='|', s=120, color=REF_COLOR, label='BH q')
axes[1].axvline(-np.log10(.05), color=MUTED, ls='--', lw=1)
axes[1].set(xlabel='−log10 value', title='registered p and q (dashed: 0.05)'); axes[1].legend()
plt.tight_layout(); plt.show()
display(fres.assign(reason_not_estimable=fres.reason_not_estimable.map(lambda v: subject_text(v) if isinstance(v, str) else v)))

# %%
summarize_checks('10 registered axis')
