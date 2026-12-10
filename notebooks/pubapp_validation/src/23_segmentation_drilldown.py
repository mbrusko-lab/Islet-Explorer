# %% [markdown]
# # 23 · Object panel: segmentation map and single-cell drill-down
#
# Clicking an object in the Plot, Trajectory or Spatial tab opens a panel that draws
#
# * the object's intra outline, its 20 µm peri band and the nearby structure objects from
#   `geometry/<case>.gpkg`, layer `segmentation`, in pixels;
# * its cells from `cells/<case>_<key>.csv`, centroids in µm converted to pixels with
#   0.3774 µm/px (`render_islet_drilldown_plot()`), coloured by cell type or a marker;
# * a composition bar chart and an intra/peri count table of those cells.
#
# The structure objects are CD34, CD31, PDPN and ColIV, stored in the geometry as the layers
# `CD34 sensitive`, `Capillary`, `Lymphatic` and `Collagen IV` (`STRUCTURE_LAYERS` in
# `pubapp_common.py`). The panel draws cells of the established cell types only: cells with a
# catch-all label (the labels the app shows as "Unclassified") are not drawn and are counted here.
#
# The panel finds the object through `islet_spatial_lookup.csv` (centroid in µm). This notebook
# checks every object: lookup ↔ geometry ↔ cell file, the position of every cell relative to the
# object's outline and band, and draws sample panels with all of their layers.

# %%
import sys; sys.path.insert(0, '.')
from pubapp_common import *
import geopandas as gpd, shapely
comp = read_parquet('summary/islets.parquet')
comp = comp[comp.object_class.isin(['Islet', 'EndocrineCluster'])].copy()
comp['case_id'] = comp['Case ID'].astype(str)
lk = pd.read_csv(DATA / 'islet_spatial_lookup.csv', dtype={'case_id': str})
print(len(comp), 'objects;', len(lk), 'lookup rows;', lk.object_class.value_counts().to_dict())

# %% [markdown]
# ## 1. Lookup, geometry and cell files agree on every object

# %%
geo = {}
for f in sorted((DATA / 'geometry').glob('*.gpkg')):
    g = gpd.read_file(f, layer='segmentation')
    g['cls'] = g.classification.astype(str).str.extract(r'"name": "([^"]+)"')[0]
    geo[str(int(f.stem))] = g
core = pd.concat([g[g.cls == 'Islet'].assign(case_id=c) for c, g in geo.items()])
band = pd.concat([g[g.cls == 'IsletExpanded'].assign(case_id=c) for c, g in geo.items()])
core = gpd.GeoDataFrame(core, geometry='geometry').set_index(['case_id', 'name'])
band = gpd.GeoDataFrame(band, geometry='geometry')
band['name'] = band.name.str.replace('_exp20um', '', regex=False)
band = band.set_index(['case_id', 'name'])
keys = pd.MultiIndex.from_arrays([comp.case_id, comp.islet_key])
check('keys', 'every object has an intra outline', int((~keys.isin(core.index)).sum()), keys.isin(core.index).all())
check('keys', 'every object has a 20 µm expanded outline', int((~keys.isin(band.index)).sum()), keys.isin(band.index).all())
check('keys', 'no outline without an object', len(core) - len(keys), len(core) == len(keys))
L = lk.set_index(['case_id', 'islet_key'])
check('keys', 'every object has a lookup row', int((~keys.isin(L.index)).sum()), keys.isin(L.index).all())
check('keys', 'lookup qupath_object_id = outline id', '',
      (L.loc[keys, 'qupath_object_id'].to_numpy() == core.loc[keys, 'qupath_object_id'].to_numpy()).all())
C = core.loc[keys]
cx = C.geometry.centroid.x.to_numpy() * PIXEL_SIZE_UM; cy = C.geometry.centroid.y.to_numpy() * PIXEL_SIZE_UM
dc = np.hypot(L.loc[keys, 'centroid_x_um'].to_numpy() - cx, L.loc[keys, 'centroid_y_um'].to_numpy() - cy)
check('keys', 'lookup centroid = outline centroid (µm)', f'max {dc.max():.2e} µm', dc.max() < 0.01)
# Areas. The app converts geometry pixels with one constant, 0.3774 µm/px. The stored areas are
# compared with the polygon area at that constant; the ratio stored / polygon is reported per subject
# with the pixel size it implies.
B = band.loc[keys]
A = C.geometry.area.to_numpy() * PIXEL_SIZE_UM ** 2
ring = np.array([b.difference(c).area for b, c in zip(B.geometry, C.geometry)]) * PIXEL_SIZE_UM ** 2
AR = pd.DataFrame(dict(case_id=comp.case_id.to_numpy(), core=comp.core_region_um2.to_numpy() / A,
                       lookup=L.loc[keys, 'area_um2'].to_numpy() / A, peri=comp.peri_region_um2.to_numpy() / ring))
per = AR.groupby('case_id').agg(['min', 'max'])
spread = max((per[(k, 'max')] - per[(k, 'min')]).max() for k in ['core', 'lookup', 'peri'])
check('areas', 'stored / polygon area is one constant per subject (intra, lookup, peri)', f'max spread {spread:.1e}', spread < 1e-6)
check('areas', 'intra, lookup and peri ratios equal each other within a subject', '',
      np.allclose(per[('core', 'min')], per[('lookup', 'min')]) and np.allclose(per[('core', 'min')], per[('peri', 'min')], atol=1e-6))
IMPLIED = (np.sqrt(per[('core', 'min')]) * PIXEL_SIZE_UM).rename('implied µm/px')
note('areas', 'stored area / area at 0.3774 µm/px, distinct values', sorted(per[('core', 'min')].round(7).unique().tolist()))
note('areas', 'implied pixel size per subject (µm/px)', IMPLIED.round(7).to_dict())
note('areas', 'largest absolute difference stored − polygon at 0.3774 (µm²)', f'{np.abs(comp.core_region_um2.to_numpy() - A).max():.1f}')
note('areas', 'centroids use 0.3774: lookup centroid − outline centroid (µm)', f'max {dc.max():.1e}')
inside = np.array([b.buffer(1e-6).contains(c) for b, c in zip(B.geometry, C.geometry)])
note('band', 'expanded outline contains the intra outline', f'{inside.sum()} of {len(inside)}')
hd = np.array([shapely.hausdorff_distance(b.exterior if b.geom_type == 'Polygon' else b.boundary,
                                           c.exterior if c.geom_type == 'Polygon' else c.boundary)
               for b, c in zip(B.geometry, C.geometry)]) * PIXEL_SIZE_UM
note('band', 'Hausdorff distance outer outline ↔ expanded outline (µm): median, max; undefined',
     f'{np.nanmedian(hd):.2f}, {np.nanmax(hd):.2f}; {int(np.isnan(hd).sum())}')
fig, axes = plt.subplots(1, 2, figsize=(14, 4))
IMPLIED.sort_values().plot.bar(ax=axes[0], color=INK); axes[0].axhline(PIXEL_SIZE_UM, color=REF_COLOR, lw=1.5, label='app constant 0.3774')
axes[0].set(ylim=(0.3773, 0.3775), ylabel='µm/px', title='pixel size implied by the stored object areas'); axes[0].legend()
axes[1].hist(hd[np.isfinite(hd)], bins=60, color=INK); axes[1].set(xlabel='µm', ylabel='objects', title='outline ↔ expanded outline, Hausdorff distance')
plt.tight_layout(); plt.show()

# %% [markdown]
# ## 2. Where every cell sits
#
# For each object's cell file: the cells' `qupath_object_id` is the object's; intra cells
# (`cell_region == 'core'`) are counted against the intra outline and peri cells against the band
# (expanded minus intra). Centroid
# position is measured, not assumed to be the assignment rule (the pipeline assigns cells by whole-cell
# association), so cells whose centroid lies outside their region are reported with their distance.

# %%
rows = []; out_rows = []; catch_all = []
for case, key in keys:
    f = DATA / 'cells' / f'{case}_{key}.csv'
    c = pd.read_csv(f, usecols=['qupath_object_id', 'X_centroid', 'Y_centroid', 'phenotype', 'cell_region', 'Cell Area'])
    cpoly = C.loc[(case, key), 'geometry']; bpoly = B.loc[(case, key), 'geometry']
    ring_poly = bpoly.difference(cpoly)
    x = c.X_centroid.to_numpy() / PIXEL_SIZE_UM; y = c.Y_centroid.to_numpy() / PIXEL_SIZE_UM
    pts = shapely.points(x, y)
    is_core = (c.cell_region == 'core').to_numpy()
    est = is_established(c.phenotype)
    if (~est).any(): catch_all.append(c.loc[~est].groupby(['phenotype', 'cell_region']).size())
    in_core = shapely.contains_xy(cpoly, x, y); in_ring = shapely.contains_xy(ring_poly, x, y)
    d_core = np.where(is_core & ~in_core, shapely.distance(cpoly, pts), 0) * PIXEL_SIZE_UM
    d_ring = np.where(~is_core & ~in_ring, shapely.distance(ring_poly, pts), 0) * PIXEL_SIZE_UM
    rows.append(dict(case_id=case, key=key, own_id=(c.qupath_object_id.astype(str) == C.loc[(case, key), 'qupath_object_id']).all(),
                     n_core=int(is_core.sum()), n_peri=int((~is_core).sum()),
                     core_out=int((is_core & ~in_core).sum()), peri_out=int((~is_core & ~in_ring).sum()),
                     peri_in_core=int((~is_core & in_core).sum()),
                     max_core_out_um=d_core.max(initial=0), max_peri_out_um=d_ring.max(initial=0)))
    k = (is_core & ~in_core) | (~is_core & ~in_ring)
    if k.any():
        out_rows.append(pd.DataFrame(dict(case_id=case, key=key, region=c.cell_region[k], dist_um=np.where(is_core, d_core, d_ring)[k],
                                          cell_area=c['Cell Area'][k])))
R = pd.DataFrame(rows); OUT = pd.concat(out_rows) if out_rows else pd.DataFrame(columns=['region', 'dist_um'])
check('cells', 'every cell file belongs to its object (qupath_object_id)', int((~R.own_id).sum()), R.own_id.all())
check('cells', 'intra / peri row counts = total_cells_core / total_cells_peri',
      '', (R.n_core.to_numpy() == comp.total_cells_core.to_numpy()).all() and (R.n_peri.to_numpy() == comp.total_cells_peri.to_numpy()).all())
note('cells', 'cells in the files (intra, peri)', f'{R.n_core.sum():,}, {R.n_peri.sum():,}')
CA = (pd.concat(catch_all).groupby(level=[0, 1]).sum().unstack(fill_value=0).rename(columns={'core': 'intra'})
      if catch_all else pd.DataFrame(columns=['intra', 'peri']))
check('cells', 'every label in the cell files is an established type or a catch-all',
      sorted(set(CA.index) - set(CATCH_ALL_LABELS)), set(CA.index) <= set(CATCH_ALL_LABELS))
note('cells', 'cells with a catch-all label, not drawn by the panel (intra, peri)',
     f'{int(CA.get("intra", pd.Series(dtype=int)).sum()):,}, {int(CA.get("peri", pd.Series(dtype=int)).sum()):,}')
print('cells with a catch-all label, by label (not drawn by the panel):'); display(CA)
note('cells', 'intra cells with centroid outside the intra outline', f'{R.core_out.sum():,} ({100 * R.core_out.sum() / R.n_core.sum():.2f} %) in {int((R.core_out > 0).sum())} objects')
note('cells', 'peri cells with centroid outside the band', f'{R.peri_out.sum():,} ({100 * R.peri_out.sum() / R.n_peri.sum():.2f} %) in {int((R.peri_out > 0).sum())} objects')
note('cells', 'peri cells with centroid inside the intra outline', int(R.peri_in_core.sum()))
if len(OUT):
    note('cells', 'distance of those centroids from their region (µm): median, 99th pct, max',
         f'{OUT.dist_um.median():.2f}, {OUT.dist_um.quantile(.99):.2f}, {OUT.dist_um.max():.2f}')
fig, axes = plt.subplots(1, 3, figsize=(18, 4.5))
for reg, col in [('core', INK), ('peri', REF_COLOR)]:
    v = OUT.loc[OUT.region == reg, 'dist_um']
    if len(v): axes[0].hist(v, bins=np.linspace(0, max(OUT.dist_um.max(), 1), 60), histtype='step', lw=2, color=col,
                            label=f'{"intra" if reg == "core" else reg} ({len(v)})')
axes[0].set(xlabel='µm outside the region', ylabel='cells', title='cells whose centroid is outside their region', yscale='log'); axes[0].legend()
if len(OUT):
    axes[1].scatter(np.sqrt(OUT.cell_area / np.pi), OUT.dist_um, s=4, alpha=.4, color=INK)
    axes[1].plot([0, 15], [0, 15], color=MUTED, lw=1)
axes[1].set(xlabel='equivalent cell radius (µm)', ylabel='µm outside', title='distance outside vs cell radius')
frac = R.assign(f=lambda d: 100 * d.core_out / d.n_core.where(d.n_core > 0)).groupby('case_id').agg(core_out=('core_out', 'sum'), n=('n_core', 'sum'))
axes[2].bar(frac.index, 100 * frac.core_out / frac.n, color=INK); axes[2].tick_params(axis='x', rotation=90)
axes[2].set(ylabel='% of intra cells', title='intra cells with centroid outside the intra outline, per subject')
plt.tight_layout(); plt.show()

# %% [markdown]
# ## 3. Sample panels
#
# Six objects, two per status (the largest and a median-sized one): intra outline, 20 µm band, the
# four structure objects within 200 µm, cells of the established types coloured by cell type (peri
# cells lighter), then the composition of the cells shown. The app's drill-down draws the layers CD34
# sensitive, Capillary, Lymphatic and Nerve; here Collagen IV is drawn in place of Nerve, under the
# owner rule of 2026-12-10 (structure objects are CD34, CD31, PDPN and ColIV).

# %%
# the app's segmentation colours for CD34 / CD31 / PDPN; ColIV has none in the app's drill-down
STRUCT_COLOR = {'CD34 sensitive': '#848484', 'Capillary': '#CC0000', 'Lymphatic': '#00AA00', 'Collagen IV': '#B07AA1'}
STRUCT = {layer: STRUCT_COLOR[layer] for layer in STRUCTURE_LAYERS.values()}
picks = []
for s in STATUSES:
    d = comp[comp['Donor Status'] == s].sort_values('total_cells_core')
    picks += [d.iloc[-1], d.iloc[len(d) // 2]]
fig, axes = plt.subplots(2, 6, figsize=(30, 10), gridspec_kw=dict(height_ratios=[3, 1.3]))
labs = sorted(set().union(*[set(pd.read_csv(DATA / 'cells' / f"{p.case_id}_{p.islet_key}.csv", usecols=['phenotype']).phenotype) for p in picks]))
labs = [l for l in labs if is_established([l])[0]]
pc = {l: plt.get_cmap('tab20')(i % 20) for i, l in enumerate(labs)}
for i, p in enumerate(picks):
    ax = axes[0, i]; case, key = p.case_id, p.islet_key
    cp = C.loc[(case, key), 'geometry']; bp = B.loc[(case, key), 'geometry']
    cx_, cy_ = cp.centroid.x, cp.centroid.y; r = 200 / PIXEL_SIZE_UM
    g = geo[case]; box = shapely.box(cx_ - r, cy_ - r, cx_ + r, cy_ + r)
    near = g[g.cls.isin(STRUCT) & g.intersects(box)]
    for cls_, gg in near.groupby('cls'):
        gg.boundary.plot(ax=ax, color=STRUCT[cls_], lw=.8)
    gpd.GeoSeries([bp]).boundary.plot(ax=ax, color=REF_COLOR, lw=1.2, ls='--')
    gpd.GeoSeries([cp]).boundary.plot(ax=ax, color=INK, lw=1.8)
    c = pd.read_csv(DATA / 'cells' / f'{case}_{key}.csv')
    n_hidden = int((~is_established(c.phenotype)).sum())
    c = c[is_established(c.phenotype)]
    for reg, a in [('peri', .35), ('core', .95)]:
        cc = c[c.cell_region == reg]
        ax.scatter(cc.X_centroid / PIXEL_SIZE_UM, cc.Y_centroid / PIXEL_SIZE_UM, s=14, c=[pc[l] for l in cc.phenotype], alpha=a, edgecolor='#444', lw=.2)
    ext = bp.bounds; pad = 30 / PIXEL_SIZE_UM
    ax.set(xlim=(ext[0] - pad, ext[2] + pad), ylim=(ext[3] + pad, ext[1] - pad), aspect='equal',
           title=f"{key} ({case}, {p['Donor Status']})\n{int(p.total_cells_core)} intra / {int(p.total_cells_peri)} peri cells; "
                 f"{n_hidden} catch-all not drawn")
    ax.set_xticks([]); ax.set_yticks([])
    bx = axes[1, i]
    t = c.groupby(['cell_region', 'phenotype']).size().unstack(0, fill_value=0)
    t = t.loc[t.sum(1).sort_values().index]
    bx.barh(t.index, t.get('core', 0), color=[pc[l] for l in t.index], label='intra')
    bx.barh(t.index, t.get('peri', 0), left=t.get('core', 0), color=[pc[l] for l in t.index], alpha=.35, label='peri')
    bx.tick_params(axis='y', labelsize=7); bx.set(xlabel='cells (dark: intra, light: peri)')
handles = [plt.Line2D([], [], color=STRUCT[layer], lw=2, label=f'{obj} ({layer})') for obj, layer in STRUCTURE_LAYERS.items()] + \
          [plt.Line2D([], [], color=INK, lw=2, label='intra outline'), plt.Line2D([], [], color=REF_COLOR, lw=1.2, ls='--', label='20 µm expanded outline')]
fig.legend(handles=handles, loc='upper center', ncol=7, fontsize=10)
plt.tight_layout(rect=(0, 0, 1, .96)); plt.show()

# %% [markdown]
# ## 4. Per subject: cells in the drill-down files

# %%
T = R.groupby('case_id').agg(objects=('key', 'size'), intra_cells=('n_core', 'sum'), peri_cells=('n_peri', 'sum'),
                              intra_out=('core_out', 'sum'), peri_out=('peri_out', 'sum'))
T = T.join(comp.groupby('case_id')['Donor Status'].first())
T['intra cells / object (median)'] = R.groupby('case_id').n_core.median()
display(T.sort_values(['Donor Status', 'objects']))

# %%
summarize_checks('23 segmentation and drill-down')
