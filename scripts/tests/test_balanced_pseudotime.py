"""The balanced pseudotime producer on synthetic cohorts.

The feature tables are drawn here from a fixed seed, so no registered file is read. `written_method` applies the
written method to one object at a time, and the producer's arrays are compared with it.
"""
import contextlib
import io
import json
import sys
import tempfile
import unittest
from functools import lru_cache
from hashlib import sha256
from pathlib import Path
from statistics import NormalDist
from types import SimpleNamespace
from unittest import mock

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'uniform'))
import balanced_pseudotime as producer

SEED = 20261204
DRAWS = 48                      # relabellings and no-effect datasets of a test build
DROPPED = 6                     # rows of each kind per donor that the cohort rule drops
ENDOCRINE = ('Beta cell', 'Alpha cell', 'Delta cell', 'CHGA+ hormone-negative')
IMMUNE = ('CD8a Tcell', 'CD4 Tcell', 'B cell', 'Macrophage_LGALS3+', 'Macrophage_LGALS3-')
INPUTS = ENDOCRINE + IMMUNE
DIRECTION = np.array([-1., 1., 1., 1., 1., 1., 1., 1., 1.])
APPLICABLE = ('Acinar cell', 'Ductal cell', 'Endothelium Blood Vessel', 'Endothelium Lymphatic', 'Fibroblast',
              'Neural', 'Stromal')
UNTYPED = ('Unresolved identity', 'Panel undetected')
GENERIC = ('Endocrine', 'Immune', 'Vascular')
REGIONS = {'intra': ('core',), 'peri': ('peri',), 'intra+peri': ('core', 'peri')}
NOT_ESTIMABLE = 'fewer than 10 donors with at least 15 objects and 5 objects where the class is present'

# Share of an object's intra cells outside the four endocrine classes, and of its peri cells, by class.
# Endothelium Lymphatic is in no object and Neural in few.
SHARES = {
    'CD8a Tcell': (.110, .016), 'CD4 Tcell': (.020, .006), 'B cell': (.007, .002),
    'Macrophage_LGALS3+': (.032, .014), 'Macrophage_LGALS3-': (.105, .055),
    'Acinar cell': (.180, .450), 'Ductal cell': (.022, .215), 'Endothelium Blood Vessel': (.090, .012),
    'Endothelium Lymphatic': (0., 0.), 'Fibroblast': (.033, .019), 'Neural': (.006, .005), 'Stromal': (.050, .024),
    'Unresolved identity': (.290, .100), 'Panel undetected': (.025, .080),
    'Endocrine': (.017, 0.), 'Immune': (.010, .001), 'Vascular': (.003, .001)}
CLASSES = ENDOCRINE + tuple(SHARES)
# Difference between the synthetic disease states: taken from the logit of the beta share and added to the log of
# the immune share.
SHIFT = {'ND': 0., 'Aab+': .25, 'T1D': .8}

# Case id, disease state, number of objects the cohort rule keeps.
MAIN = ((6001, 'ND', 160), (6002, 'ND', 110), (6003, 'ND', 90), (6004, 'ND', 70), (6005, 'ND', 50),
        (6101, 'Aab+', 60), (6102, 'Aab+', 20), (6103, 'Aab+', 35), (6104, 'Aab+', 18),
        (6201, 'T1D', 16), (6202, 'T1D', 28), (6203, 'T1D', 22))
SMALL = ((6001, 'ND', 40), (6002, 'ND', 30), (6003, 'ND', 24), (6004, 'ND', 18),
         (6101, 'Aab+', 30), (6102, 'Aab+', 22), (6103, 'Aab+', 18), (6104, 'Aab+', 16),
         (6201, 'T1D', 24), (6202, 'T1D', 20), (6203, 'T1D', 16), (6204, 'T1D', 16))
NULL = ((6001, 'ND', 120), (6002, 'ND', 90), (6003, 'ND', 70), (6004, 'ND', 60), (6005, 'ND', 50), (6006, 'ND', 40),
        (6101, 'Aab+', 100), (6102, 'Aab+', 60), (6103, 'Aab+', 50), (6104, 'Aab+', 45), (6105, 'Aab+', 40),
        (6201, 'T1D', 80), (6202, 'T1D', 50), (6203, 'T1D', 40))


# ------------------------------------------------------------------------------------------------ synthetic tables

def feature_table(donors, seed=SEED, endocrine_counts=None, dropped=DROPPED):
    """A feature table with one row per object, in random row order.

    Each donor gets the objects the cohort rule keeps, then `dropped` rows each without a beta cell, without an
    eligible pair, and without either. About six objects in a hundred have eight times the immune share of the
    others. The object class is drawn with a chance that grows with the endocrine count."""
    rng = np.random.default_rng(seed)
    share = np.array(list(SHARES.values()))
    immune = np.isin(list(SHARES), IMMUNE)
    parts = []
    for case_id, status, n in donors:
        rows = n + 3 * dropped
        if endocrine_counts is None:
            n_endocrine = np.maximum(1, np.rint(np.exp(rng.normal(1.7, 1.25, rows)))).astype(int)
        else:
            assert len(endocrine_counts[case_id]) == n
            n_endocrine = np.r_[endocrine_counts[case_id], np.full(3 * dropped, 4)]
        beta = 1 + rng.binomial(n_endocrine - 1, 1 / (1 + np.exp(SHIFT[status] - .5 + rng.normal(0, .25))))
        intra = [beta, rng.multinomial(n_endocrine - beta, (.62, .28, .10))]
        peri = [rng.binomial(1, .04, (rows, len(ENDOCRINE)))]
        more_immune = np.exp(SHIFT[status] + rng.normal(0, .3)) * np.where(rng.random(rows) < .06, 8., 1.)
        for region, column, cells in ((intra, 0, rng.poisson(.3 + .14 * n_endocrine)),
                                      (peri, 1, 1 + rng.poisson(10 + 7 * np.sqrt(n_endocrine)))):
            p = share[:, column] * np.where(immune, more_immune[:, None], 1.)
            region.append(rng.multinomial(cells, p / p.sum(1, keepdims=True)))
        intra, peri = np.column_stack(intra), np.column_stack(peri)
        no_beta = np.zeros(rows, bool)
        no_beta[n:n + dropped] = no_beta[n + 2 * dropped:] = True
        intra[no_beta, 1] += intra[no_beta, 0]
        intra[no_beta, 0] = 0
        n_endocrine = intra[:, :len(ENDOCRINE)].sum(1)
        part = {'case_id': case_id, 'donor_status': status,
                'object_class': np.where(rng.random(rows) < n_endocrine / (n_endocrine + 8.), 'Islet',
                                         'EndocrineCluster'),
                'eligible_pair_current': np.arange(rows) < n + dropped,
                'total_cells_core': intra.sum(1), 'total_cells_peri': peri.sum(1), 'n_endocrine_core': n_endocrine,
                'core_area_um2': np.round(intra.sum(1) * 79. * np.exp(rng.normal(0, .3, rows)), 2)}
        for j, name in enumerate(CLASSES):
            part[f'n_core_{name}'] = intra[:, j]
            part[f'n_peri_{name}'] = peri[:, j]
        parts.append(pd.DataFrame(part))
    table = pd.concat(parts, ignore_index=True)
    words = rng.integers(0, 2 ** 32, size=(len(table), 4), dtype=np.uint64).tolist()
    table.insert(0, 'qupath_object_id', [f'{a:08x}-{b >> 16:04x}-{b & 0xffff:04x}-{c >> 16:04x}-{c & 0xffff:04x}{d:08x}'
                                         for a, b, c, d in words])
    return table.iloc[rng.permutation(len(table))].reset_index(drop=True)


def exact_table():
    """Endocrine counts on both sides of the two limits of the exact-count rule.

    Reference objects of other donors with the same count, seen from an ND object and from another object:
    one cell 220 and 330; two cells 29 or 30 and 44; three cells 20 and 30; four cells 100 and 150."""
    filler = np.repeat((5, 6, 8, 12, 20, 40), (10, 8, 8, 6, 4, 4))
    counts = {case: np.r_[np.repeat((1, 2, 3, 4), (110, twos, 10, 50)), filler]
              for case, twos in ((7001, 15), (7002, 15), (7003, 14))}
    donors = [(case, 'ND', len(n)) for case, n in counts.items()]
    for case, status in ((7101, 'Aab+'), (7201, 'T1D')):
        counts[case] = np.r_[np.repeat((1, 2, 3, 4), 5), filler[:10]]
        donors.append((case, status, len(counts[case])))
    return feature_table(donors, endocrine_counts=counts)


def tied_table():
    """The exact-count cohort with areas in steps of 100, so many objects share a place in the size plane."""
    table = exact_table()
    return table.assign(core_area_um2=np.maximum(100., np.round(table.core_area_um2, -2)))


TABLES = {'main': lambda: feature_table(MAIN), 'small': lambda: feature_table(SMALL),
          'null': lambda: feature_table(NULL, dropped=0), 'exact': exact_table, 'tied': tied_table}


@lru_cache(maxsize=None)
def table(name):
    """A cached table. Tests copy it before they change it."""
    return TABLES[name]()


@lru_cache(maxsize=None)
def fitted(name):
    cohort = producer.load_cohort(table(name))
    fit = producer.Fit(cohort)
    result = fit.scores()
    return SimpleNamespace(table=table(name), cohort=cohort, fit=fit, result=result,
                           pseudotime=fit.percentile(result.score))


@lru_cache(maxsize=None)
def written(name):
    return written_method(table(name))


@lru_cache(maxsize=None)
def built(name='small'):
    return producer.build(table(name), DRAWS, DRAWS, 1, log=quiet)


@lru_cache(maxsize=None)
def feature_rows():
    m = fitted('main')
    return producer.feature_tests(m.cohort, m.fit, m.result)


def quiet(*_):
    """Drops the progress lines of a build."""


def kept(features):
    """Rows the cohort rule keeps."""
    return features.eligible_pair_current & (features['n_core_Beta cell'] > 0)


def assert_same_build(case, a, b):
    """Two builds with the same tables and the same record, value for value."""
    for name in ('objects', 'donors', 'features'):
        pd.testing.assert_frame_equal(a[name], b[name], check_exact=True)
    text = [json.dumps(build['ready'], sort_keys=True, default=lambda value: value.item()) for build in (a, b)]
    case.assertEqual(*text)


# -------------------------------------------------------------------------------- the method, one object at a time

def donor_shares(donor, among):
    """Weights that give every donor with an object in `among` the same total. Other objects get none."""
    weight = np.array([1 / (among & (donor == d)).sum() if a else 0. for d, a in zip(donor, among)])
    return weight / weight.sum()


def standardized(*columns, over=slice(None)):
    """Columns side by side, each minus its mean and divided by its SD with divisor n, both over the rows `over`."""
    xy = np.column_stack(columns)
    return (xy - xy[over].mean(0)) / xy[over].std(0)


def nearest(plane, i, candidates, limit=200):
    """`candidates` by squared distance to object i in the plane, nearest first, ties in table order."""
    distance = ((plane[candidates] - plane[i]) ** 2).sum(1)
    return candidates[np.argsort(distance, kind='stable')][:limit]


def normal_score(value, members, weights, zscore=False):
    """Weighted mid-rank percentile of `value` among `members`, as a standard normal quantile within its limits.

    With `zscore`, the distance of `value` from the weighted mean of `members` in weighted SDs, within the same
    limit, and 0 when the members do not vary."""
    if zscore:
        mean = (weights * members).sum() / weights.sum()
        sd = np.sqrt((weights * (members - mean) ** 2).sum() / weights.sum())
        return min(max((value - mean) / sd, -3.), 3.) if sd > 0 else 0.
    p = (weights[members < value].sum() + .5 * weights[members == value].sum()) / weights.sum()
    return min(max(NormalDist().inv_cdf(min(max(p, .001), .999)), -3.), 3.)


def mid_percentile(score, weight):
    """Weight of the objects with a smaller score plus half the weight of those with the same score."""
    return np.array([weight[score < s].sum() + .5 * weight[score == s].sum() for s in score])


def half_scores(z, centre, weight, columns=range(len(INPUTS))):
    """Signed normal scores summed in each half and divided by the half's donor-weighted SD."""
    signed = (z - centre) * DIRECTION
    sums = np.column_stack([signed[:, [j for j in columns if (j >= len(ENDOCRINE)) == half]].sum(1)
                            for half in (False, True)])
    scale = np.sqrt((weight[:, None] * (sums - (weight[:, None] * sums).sum(0)) ** 2).sum(0))
    return sums / scale, scale


def written_method(features, neighbours=200, exact_max=3, with_area=True, zscore=False, immune='all'):
    """Steps 1 to 12 of the written method. Arrays follow the UUID byte order.

    The arguments after `features` are what a setting variant changes: the size of a comparison set, the largest
    endocrine count of the exact-count rule, the area in the two size planes, the normal score, and the cells the
    immune fractions are taken over ('all', 'typed' or 'peri')."""
    t = features[kept(features)]
    t = t.iloc[sorted(range(len(t)), key=lambda k: t.qupath_object_id.iloc[k].encode())].reset_index(drop=True)
    donor = t.case_id.astype(str).to_numpy()
    nd = (t.donor_status == 'ND').to_numpy()
    n_endocrine = t.n_endocrine_core.to_numpy(float)
    cells = (t.total_cells_core + t.total_cells_peri).to_numpy(float)
    area = t.core_area_um2.to_numpy(float)
    untyped = sum(t[f'n_{r}_{x}'].to_numpy(float) for r in ('core', 'peri') for x in UNTYPED)
    n_immune = {'all': cells, 'typed': cells - untyped, 'peri': t.total_cells_peri.to_numpy(float)}[immune]
    immune_regions = ('peri',) if immune == 'peri' else ('core', 'peri')
    fractions = np.column_stack([t[f'n_core_{x}'] / n_endocrine for x in ENDOCRINE] +
                                [sum(t[f'n_{r}_{x}'] for r in immune_regions) / n_immune for x in IMMUNE])
    w_ref, w = donor_shares(donor, nd), donor_shares(donor, np.ones(len(t), bool))
    log_area = [np.log(area)] if with_area else []
    planes = (standardized(np.log(n_endocrine), *log_area), standardized(np.log(n_immune), *log_area))
    z, sets, exact = np.empty(fractions.shape), [], np.zeros(len(t), bool)
    for i in range(len(t)):
        candidates = np.flatnonzero(nd & (donor != donor[i]))
        chosen = [nearest(plane, i, candidates, neighbours) for plane in planes]
        same = candidates[n_endocrine[candidates] == n_endocrine[i]]
        if n_endocrine[i] <= exact_max and len(same) >= 30:
            chosen[0], exact[i] = same, True
        sets.append(chosen)
        for j in range(len(INPUTS)):
            members = chosen[j >= len(ENDOCRINE)]
            z[i, j] = normal_score(fractions[i, j], fractions[members, j], w_ref[members], zscore)
    centre = (w_ref[:, None] * z).sum(0)
    halves, scale = half_scores(z, centre, w)
    score = np.round(halves.mean(1), 9)
    return SimpleNamespace(t=t, uuid=t.qupath_object_id.to_numpy(), donor=donor, nd=nd, cells=cells, area=area,
                           n_endocrine=n_endocrine, w=w, w_ref=w_ref, sets=sets, exact=exact, z=z, centre=centre,
                           scale=scale, halves=halves, score=score, pseudotime=mid_percentile(score, w))


def written_feature_score(w, count, denominator):
    """Normal score of count / denominator among the 200 nearest ND objects of other donors with a denominator."""
    usable = denominator > 0
    plane = standardized(np.log(np.where(usable, denominator, 1.)), np.log(w.area), over=usable)
    fraction = count / np.where(usable, denominator, 1.)
    z = np.full(len(count), np.nan)
    for i in np.flatnonzero(usable):
        members = nearest(plane, i, np.flatnonzero(w.nd & usable & (w.donor != w.donor[i])))
        z[i] = normal_score(fraction[i], fraction[members], w.w_ref[members])
    return z


def partial_correlation(y, x, covariates):
    """Correlation of y and x at fixed covariates, read from the inverse of their joint covariance. None when that
    covariance has no inverse."""
    covariance = np.cov(np.column_stack([y, x, covariates]), rowvar=False)
    if np.linalg.matrix_rank(covariance) < len(covariance):
        return None
    precision = np.linalg.inv(covariance)
    return -precision[0, 1] / np.sqrt(precision[0, 0] * precision[1, 1])


def signed_rank_p(r):
    """Exact two-sided Wilcoxon signed-rank p-value for values without ties or zeros."""
    rank = np.argsort(np.argsort(np.abs(r))) + 1
    plus = int(rank[r > 0].sum())
    ways = np.zeros(int(rank.sum()) + 1)        # ways[k]: sign patterns whose positive ranks sum to k
    ways[0] = 1
    for k in rank:
        ways[k:] += ways[:-k].copy()
    ways /= ways.sum()
    return min(1., 2 * min(ways[:plus + 1].sum(), ways[plus:].sum()))


def written_donor_test(w, value, present, target):
    """The across-donor test of one feature: partial correlations within donors, their median and signed-rank p.

    Objects without a value are left out. A donor counts with at least 15 objects and 5 where the class is present,
    and the test needs 10 donors."""
    usable = np.isfinite(value)
    covariates = np.column_stack([np.log(w.cells), np.log(w.area)])
    r, t1d = [], 0
    for d in sorted(set(w.donor)):
        rows = (w.donor == d) & usable
        if rows.sum() < 15 or (present & rows).sum() < 5:
            continue
        one = partial_correlation(value[rows], target[rows], covariates[rows])
        if one is not None:
            r.append(one)
            t1d += w.t.donor_status[rows].iloc[0] == 'T1D'
    r = np.array(r)
    out = dict(n_donors=len(r), n_t1d_donors=int(t1d), estimable=len(r) >= 10,
               percent_objects_present=100 * float(present[usable].mean()))
    if out['estimable']:
        out.update(median_partial_r=float(np.median(r)), p_value=signed_rank_p(r),
                   n_donors_same_sign=int((np.sign(r) == np.sign(np.median(r))).sum()))
    return out


def input_count(w, name):
    """Cells of an input class in the region its fraction is taken over."""
    return sum(w.t[f'n_{r}_{name}'].to_numpy(float) for r in (('core',) if name in ENDOCRINE else ('core', 'peri')))


@lru_cache(maxsize=None)
def written_feature_rows():
    """Every feature row of the main cohort as the written method gives it, by feature."""
    w = written('main')
    rows = {}
    for region, parts in REGIONS.items():
        denominator = sum((w.t[f'total_cells_{r}'] - w.t[[f'n_{r}_{x}' for x in IMMUNE]].sum(1)).to_numpy(float)
                          for r in parts)
        for name in APPLICABLE:
            count = sum(w.t[f'n_{r}_{name}'].to_numpy(float) for r in parts)
            value = written_feature_score(w, count, denominator)
            rows[f'{name} [{region}]'] = dict(count=count, denominator=denominator, value=value,
                                              **written_donor_test(w, value, count > 0, w.score))
    for j, name in enumerate(INPUTS):
        count, other_half = input_count(w, name), w.halves[:, 1 if name in ENDOCRINE else 0]
        rows[f'{name} [input]'] = dict(count=count, **written_donor_test(w, w.z[:, j], count > 0, other_half))
    return rows


def rank_correlation(a, b):
    """Spearman correlation as the Pearson correlation of average ranks."""
    return float(pd.Series(a).rank().corr(pd.Series(b).rank()))


def kruskal_wallis(value, group):
    """Kruskal-Wallis H from the rank sums of the groups. Values equal at nine decimals share their mean rank."""
    value, group = pd.Series(np.round(np.asarray(value, float), 9)), np.asarray(group)
    rank, n = value.rank().to_numpy(), len(value)
    sums = sum(rank[group == g].sum() ** 2 / (group == g).sum() for g in np.unique(group))
    tied = value.value_counts().to_numpy(float)
    return (12 / (n * (n + 1)) * sums - 3 * (n + 1)) / (1 - (tied ** 3 - tied).sum() / (n ** 3 - n))


# --------------------------------------------------------------------------------------------------- the cohort

class CohortRuleTest(unittest.TestCase):
    def test_objects_need_a_beta_cell_and_an_eligible_pair(self):
        features, cohort = table('main'), fitted('main').cohort
        beta, eligible = features['n_core_Beta cell'] > 0, features.eligible_pair_current
        for dropped in (eligible & ~beta, ~eligible & beta, ~eligible & ~beta):
            self.assertEqual(int(dropped.sum()), DROPPED * len(MAIN))
        self.assertEqual(sorted(cohort.uuid), sorted(features.qupath_object_id[beta & eligible]))
        self.assertEqual(pd.Series(cohort.donor).value_counts().to_dict(), {str(case): n for case, _, n in MAIN})
        self.assertEqual(dict(zip(cohort.donors, cohort.donor_status)), {str(case): status for case, status, _ in MAIN})

    def test_one_beta_cell_is_enough(self):
        cohort = fitted('main').cohort
        self.assertEqual(cohort.n_endocrine.min(), 1)
        self.assertGreater(int((cohort.n_endocrine < 4).sum()), 100)

    def test_objects_follow_the_uuid_byte_order(self):
        cohort = fitted('main').cohort
        self.assertEqual(list(cohort.uuid), sorted(cohort.uuid, key=str.encode))
        features = table('small').copy()
        upper = np.arange(len(features)) % 2 == 0
        features.loc[upper, 'qupath_object_id'] = features.qupath_object_id[upper].str.upper()
        got = list(producer.load_cohort(features).uuid)
        self.assertEqual(got, sorted(got, key=str.encode))
        self.assertNotEqual(got, sorted(got, key=str.lower))

    def test_duplicated_uuids_are_refused(self):
        features = table('small').copy()
        first, second = features.index[kept(features)][:2]
        features.loc[second, 'qupath_object_id'] = features.loc[first, 'qupath_object_id']
        with self.assertRaisesRegex(ValueError, 'UUID'):
            producer.load_cohort(features)

    def test_a_donor_needs_one_known_disease_state(self):
        features = table('small')
        row = features.index[kept(features) & (features.case_id == 6001)][0]
        two_states = features.copy()
        two_states.loc[row, 'donor_status'] = 'T1D'
        unknown = features.assign(donor_status=features.donor_status.where(features.case_id != 6101, 'Other'))
        for changed in (two_states, unknown):
            with self.assertRaisesRegex(ValueError, 'disease state'):
                producer.load_cohort(changed)

    def test_the_endocrine_count_must_equal_its_four_classes(self):
        features = table('small')
        self.assertTrue((features.n_core_Endocrine[kept(features)] > 0).any())      # a label without a subtype
        row = features.index[kept(features)][0]
        for step in (1, -1):
            changed = features.copy()
            changed.loc[row, 'n_endocrine_core'] += step
            with self.assertRaisesRegex(ValueError, 'four classes'):
                producer.load_cohort(changed)

    def test_a_kept_object_needs_a_peri_cell_and_a_positive_area(self):
        features = table('small')
        row, other = features.index[kept(features)][0], features.index[~kept(features)][0]
        for column, value in (('total_cells_peri', 0), ('core_area_um2', 0.), ('core_area_um2', np.nan)):
            changed = features.copy()
            changed.loc[row, column] = value
            with self.assertRaisesRegex(ValueError, 'peri cell'):
                producer.load_cohort(changed)
            dropped = features.copy()
            dropped.loc[other, column] = value          # a row the rule drops is not checked
            self.assertEqual(len(producer.load_cohort(dropped)), len(fitted('small').cohort))


class RowOrderTest(unittest.TestCase):
    def test_shuffled_rows_give_the_same_scores_and_pseudotime_by_uuid(self):
        m = fitted('main')
        want = {'score': dict(zip(m.cohort.uuid, m.result.score)), 'pseudotime': dict(zip(m.cohort.uuid, m.pseudotime))}
        order = np.random.default_rng(7).permutation(len(m.table))
        for features in (m.table.iloc[order], m.table.iloc[::-1].reset_index(drop=True)):
            self.assertFalse(np.array_equal(features.qupath_object_id.to_numpy(), m.table.qupath_object_id.to_numpy()))
            cohort = producer.load_cohort(features)
            fit = producer.Fit(cohort)
            result = fit.scores()
            self.assertEqual(dict(zip(cohort.uuid, result.score)), want['score'])
            self.assertEqual(dict(zip(cohort.uuid, fit.percentile(result.score))), want['pseudotime'])
            np.testing.assert_array_equal(result.z, m.result.z)
            np.testing.assert_array_equal(fit.w, m.fit.w)

    def test_shuffled_rows_give_the_same_build(self):
        features = table('small')
        shuffled = features.iloc[np.random.default_rng(11).permutation(len(features))].reset_index(drop=True)
        assert_same_build(self, built('small'), producer.build(shuffled, DRAWS, DRAWS, 1, log=quiet))


class DeterminismTest(unittest.TestCase):
    def test_the_synthetic_table_is_the_same_on_every_draw(self):
        pd.testing.assert_frame_equal(feature_table(SMALL), table('small'), check_exact=True)

    def test_two_builds_of_one_table_are_identical(self):
        assert_same_build(self, built('small'), producer.build(feature_table(SMALL), DRAWS, DRAWS, 1, log=quiet))

    def test_the_draws_do_not_depend_on_the_number_of_workers(self):
        one, two = built('small'), producer.build(table('small'), DRAWS, DRAWS, 2, log=quiet)
        assert_same_build(self, one, two)
        self.assertEqual(two['ready']['relabelling_test']['draws'], DRAWS)
        self.assertEqual(two['ready']['no_effect_simulation']['draws'], DRAWS)
        self.assertGreater(DRAWS, producer.CHUNKS)          # some chunks hold more than one draw


# ---------------------------------------------------------------------------------------- weights and reference

class DonorBalanceTest(unittest.TestCase):
    def test_every_donor_has_the_same_total_weight(self):
        m = fitted('main')
        totals = pd.Series(m.fit.w).groupby(m.cohort.donor).sum()
        self.assertEqual(len(totals), len(MAIN))
        np.testing.assert_allclose(totals, 1 / len(MAIN), rtol=0, atol=1e-12)
        reference = pd.Series(m.fit.w_reference).groupby(m.cohort.donor).sum()
        nd = [str(case) for case, status, _ in MAIN if status == 'ND']
        np.testing.assert_allclose(reference[nd], 1 / len(nd), rtol=0, atol=1e-12)
        self.assertTrue((reference.drop(nd) == 0).all())

    def test_a_donor_with_ten_times_the_objects_has_the_same_total_weight(self):
        m = fitted('main')
        large, small = m.cohort.donor == '6001', m.cohort.donor == '6201'
        self.assertEqual((int(large.sum()), int(small.sum())), (160, 16))
        self.assertAlmostEqual(float(m.fit.w[large].sum()), float(m.fit.w[small].sum()), places=12)
        np.testing.assert_allclose(m.fit.w[small], 10 * m.fit.w[large][0], rtol=1e-12)

    def test_pseudotime_is_the_donor_weighted_mid_percentile_of_the_score(self):
        m = fitted('main')
        np.testing.assert_allclose(m.pseudotime, mid_percentile(m.result.score, m.fit.w), rtol=0, atol=1e-12)
        self.assertTrue(((m.pseudotime > 0) & (m.pseudotime < 1)).all())
        tied = np.round(m.result.score, 1)
        self.assertLess(len(np.unique(tied)), len(tied) / 10)
        np.testing.assert_allclose(m.fit.percentile(tied), mid_percentile(tied, m.fit.w), rtol=0, atol=1e-12)

    def test_the_donor_weighted_mean_pseudotime_is_one_half(self):
        m = fitted('main')
        self.assertAlmostEqual(float((m.fit.w * m.pseudotime).sum()), .5, places=12)
        self.assertAlmostEqual(float((m.fit.w * m.fit.percentile(np.round(m.result.score, 1))).sum()), .5, places=12)
        self.assertNotAlmostEqual(float(m.pseudotime.mean()), .5, places=3)        # objects do not count equally


class ReferenceRuleTest(unittest.TestCase):
    def test_the_reference_mean_of_the_score_is_zero(self):
        for name in ('main', 'exact'):
            m = fitted(name)
            self.assertLess(abs(float((m.fit.w_reference * m.result.score).sum())), 1e-9)
            np.testing.assert_allclose((m.fit.w_reference[:, None] * m.result.halves).sum(0), 0, atol=1e-12)
            np.testing.assert_allclose((m.fit.w_reference[:, None] * m.result.z).sum(0), m.result.centre, atol=1e-12)

    def test_comparison_sets_hold_reference_objects_of_other_donors_only(self):
        for name in ('main', 'exact'):
            cohort, fit = fitted(name).cohort, fitted(name).fit
            for members, weights, total in fit.sets:
                inside = weights > 0
                owner, member = np.repeat(np.arange(len(cohort)), inside.sum(1)), members[inside]
                self.assertTrue(inside.any(1).all())
                self.assertTrue((cohort.status[member] == 'ND').all())
                self.assertTrue((cohort.donor[member] != cohort.donor[owner]).all())      # the object itself included
                self.assertTrue((cohort.status[owner] == 'ND').any() and (cohort.status[owner] != 'ND').any())
                np.testing.assert_allclose(weights[inside], fit.w_reference[member], rtol=0, atol=0)
                np.testing.assert_allclose(total, weights.sum(1), rtol=0, atol=1e-15)

    def test_comparison_sets_follow_the_written_rule(self):
        for name in ('main', 'exact', 'tied'):
            fit, w = fitted(name).fit, written(name)
            for plane, (members, weights, _) in enumerate(fit.sets):
                for i in range(len(w.uuid)):
                    got, want = members[i][weights[i] > 0].tolist(), w.sets[i][plane].tolist()
                    if plane == 0 and w.exact[i]:
                        got, want = sorted(got), sorted(want)       # every object of that count, in any order
                    self.assertEqual(got, want, (name, plane, i))

    def test_the_exact_count_rule_needs_at_most_three_cells_and_at_least_thirty_candidates(self):
        m = fitted('exact')
        cohort, (members, weights, _) = m.cohort, m.fit.sets[0]
        size = (weights > 0).sum(1)
        count = cohort.n_endocrine
        same = np.array([((cohort.status == 'ND') & (cohort.donor != d) & (count == k)).sum()
                         for d, k in zip(cohort.donor, count)])
        rule = (count <= 3) & (same >= 30)
        np.testing.assert_array_equal(size[rule], same[rule])
        for i in np.flatnonzero(rule):
            self.assertTrue((count[members[i][weights[i] > 0]] == count[i]).all())
        self.assertGreater(int(size[rule].max()), 200)              # not limited to 200
        self.assertEqual(int(size[rule].min()), 30)                 # thirty candidates are enough
        self.assertTrue((same[~rule & (count <= 3)] == 29).any())   # twenty-nine are not
        self.assertTrue((same[count == 4] >= 100).all())            # a fourth cell ends the rule
        self.assertTrue((size[~rule] == 200).all())
        for i in np.flatnonzero(~rule & (count <= 4)):
            self.assertTrue((count[members[i][weights[i] > 0]] != count[i]).any())
        immune_members, immune_weights, _ = m.fit.sets[1]            # the immune plane has no such rule
        self.assertTrue(((immune_weights > 0).sum(1) == 200).all())
        for i in np.flatnonzero(rule):
            self.assertTrue((count[immune_members[i][immune_weights[i] > 0]] != count[i]).any())

    def test_an_object_needs_reference_objects_of_another_donor(self):
        features = table('small')
        one_reference_donor = producer.load_cohort(features[features.case_id.isin((6001, 6101, 6201))])
        with self.assertRaisesRegex(ValueError, 'no reference object to be compared with'):
            producer.Fit(one_reference_donor)
        no_reference = producer.load_cohort(features[features.donor_status != 'ND'])
        with self.assertRaisesRegex(ValueError, 'No reference object'):
            producer.Fit(no_reference)

    def test_diagnosis_only_names_the_reference_donors(self):
        m = fitted('main')
        swapped = m.table.assign(donor_status=m.table.donor_status.map({'ND': 'ND', 'Aab+': 'T1D', 'T1D': 'Aab+'}))
        cohort = producer.load_cohort(swapped)
        fit = producer.Fit(cohort)
        result = fit.scores()
        self.assertNotEqual(list(cohort.donor_status), list(m.cohort.donor_status))
        np.testing.assert_array_equal(result.score, m.result.score)
        np.testing.assert_array_equal(fit.percentile(result.score), m.pseudotime)


class WrittenMethodTest(unittest.TestCase):
    def test_the_producer_matches_the_method_applied_to_one_object_at_a_time(self):
        for name in ('main', 'exact', 'tied'):
            m, w = fitted(name), written(name)
            np.testing.assert_array_equal(m.cohort.uuid, w.uuid)
            np.testing.assert_allclose(m.fit.w, w.w, rtol=0, atol=1e-15)
            np.testing.assert_allclose(m.fit.w_reference, w.w_ref, rtol=0, atol=1e-15)
            np.testing.assert_allclose(m.result.z, w.z, rtol=0, atol=1e-9)
            np.testing.assert_allclose(m.result.centre, w.centre, rtol=0, atol=1e-9)
            np.testing.assert_allclose(m.result.scale, w.scale, rtol=0, atol=1e-9)
            np.testing.assert_allclose(m.result.halves, w.halves, rtol=0, atol=1e-9)
            np.testing.assert_allclose(m.result.score, w.score, rtol=0, atol=1.5e-9)
            np.testing.assert_allclose(m.pseudotime, w.pseudotime, rtol=0, atol=1e-9)

    def test_the_score_is_the_mean_of_the_two_halves_at_nine_decimals(self):
        m = fitted('main')
        np.testing.assert_array_equal(m.result.score, np.round((m.result.halves[:, 0] + m.result.halves[:, 1]) / 2, 9))
        np.testing.assert_array_equal(m.result.score, np.round(m.result.score, 9))
        self.assertFalse(np.array_equal(m.result.score, np.round(m.result.score, 8)))
        for half in range(2):                                           # each half has unit donor-weighted SD
            centred = m.result.halves[:, half] - (m.fit.w * m.result.halves[:, half]).sum()
            self.assertAlmostEqual(float((m.fit.w * centred ** 2).sum()), 1., places=12)


class NormalScoreTest(unittest.TestCase):
    @staticmethod
    def score(members, value, weights=None):
        """Normal score of `value` in a comparison set of member values."""
        members = np.asarray(members, float)
        weights = np.ones(len(members)) if weights is None else np.asarray(weights, float)
        sets = (np.arange(len(members))[None, :], weights[None, :], np.array([weights.sum()]))
        return float(producer._normal_score(members, np.array([float(value)]), sets)[0])

    def test_percentiles_stop_at_one_and_999_per_thousand(self):
        with mock.patch.object(producer, 'Z_CLIP', np.inf):
            self.assertAlmostEqual(self.score(np.arange(50), -1), NormalDist().inv_cdf(.001), places=12)
            self.assertAlmostEqual(self.score(np.arange(50), 99), NormalDist().inv_cdf(.999), places=12)
            self.assertAlmostEqual(self.score(np.arange(5000), .5), NormalDist().inv_cdf(.001), places=12)
            self.assertAlmostEqual(self.score(np.arange(5000), 9.5), NormalDist().inv_cdf(.002), places=12)

    def test_normal_scores_stop_at_three(self):
        self.assertEqual(self.score(np.arange(50), -1), -3.)
        self.assertEqual(self.score(np.arange(50), 99), 3.)
        with mock.patch.object(producer, 'P_CLIP', 0.):                 # the limit holds without the percentile's
            self.assertEqual(self.score(np.arange(50), -1), -3.)
            self.assertEqual(self.score(np.arange(50), 99), 3.)
        self.assertEqual(self.score(np.arange(5000), 4993.5), 3.)       # percentile .9988, quantile above 3
        self.assertAlmostEqual(self.score(np.arange(5000), 4989.5), NormalDist().inv_cdf(.998), places=12)
        z = fitted('main').result.z
        self.assertTrue((np.abs(z) <= 3).all() and (z == 3).any())

    def test_equal_values_give_the_mid_percentile(self):
        self.assertEqual(self.score(np.full(40, .25), .25), 0.)
        self.assertEqual(self.score(np.zeros(7), 0., weights=(.4, .1, .1, .1, .1, .1, .1)), 0.)

    def test_ties_count_half_and_members_count_by_their_weight(self):
        members, weights = (1., 2., 2., 5.), (.1, .2, .3, .4)
        self.assertAlmostEqual(self.score(members, 2, weights), NormalDist().inv_cdf(.1 + .25), places=12)
        self.assertAlmostEqual(self.score(members, 3, weights), NormalDist().inv_cdf(.6), places=12)
        self.assertAlmostEqual(self.score(members, 5, weights), NormalDist().inv_cdf(.6 + .2), places=12)
        self.assertAlmostEqual(self.score(members, 2), NormalDist().inv_cdf(.5), places=12)
        padded = (np.array([[0, 1, 2, 3, 0, 0]]), np.array([[.1, .2, .3, .4, 0., 0.]]), np.array([1.]))
        got = producer._normal_score(np.array(members), np.array([2.]), padded)[0]
        self.assertAlmostEqual(float(got), NormalDist().inv_cdf(.35), places=12)


# ------------------------------------------------------------------------------------------------- one cell changed

class DirectionTest(unittest.TestCase):
    """One cell of an object changes. Its comparison sets, the reference fractions, the centres and the scales stay
    as fitted."""

    def rescored(self, endocrine=None, immune=None, n_immune=None):
        m = fitted('main')
        own = (m.cohort.endocrine if endocrine is None else endocrine, m.cohort.n_endocrine,
               m.fit.immune if immune is None else immune, m.fit.n_immune if n_immune is None else n_immune)
        z = m.fit.input_scores(own=own)
        return z, m.fit.combine(z, centre=m.result.centre, scale=m.result.scale).score

    def immune_change(self, name, step, total):
        """Adds `step` cells to one immune class and `total` cells to the cell count of every object where that can
        be done. Returns those objects, the normal scores and the scores."""
        m = fitted('main')
        j = IMMUNE.index(name)
        valid = (m.fit.immune[:, j] + step >= 0) & (m.fit.n_immune + total >= 1)
        if not total and step > 0:              # the cell comes from a class outside the nine inputs
            valid &= m.fit.n_immune - m.cohort.n_endocrine - m.fit.immune.sum(1) >= 1
        immune = m.fit.immune.copy()
        immune[valid, j] += step
        z, score = self.rescored(immune=immune, n_immune=m.fit.n_immune + total * valid)
        return valid, z, score

    def test_unchanged_counts_give_the_fitted_score(self):
        m = fitted('main')
        z, score = self.rescored()
        np.testing.assert_array_equal(z, m.result.z)
        np.testing.assert_array_equal(score, m.result.score)

    def test_one_beta_cell_called_alpha_never_lowers_the_score(self):
        m = fitted('main')
        endocrine = m.cohort.endocrine.copy()
        endocrine[:, 0] -= 1
        endocrine[:, 1] += 1
        change = self.rescored(endocrine=endocrine)[1] - m.result.score
        self.assertFalse((change < 0).any())
        self.assertGreater(float((change > 0).mean()), .9)

    def test_an_endocrine_cell_called_another_class_moves_the_score_one_way(self):
        m = fitted('main')
        for j, name in enumerate(ENDOCRINE[1:], 1):
            for source, target, way in ((0, j, 1), (j, 0, -1)):         # from beta, then back to beta
                with self.subTest(endocrine_class=name, from_beta=source == 0):
                    valid = m.cohort.endocrine[:, source] >= 1
                    endocrine = m.cohort.endocrine.copy()
                    endocrine[valid, source] -= 1
                    endocrine[valid, target] += 1
                    z, score = self.rescored(endocrine=endocrine)
                    change = (score - m.result.score)[valid] * way
                    self.assertGreater(int(valid.sum()), 150)
                    self.assertFalse((change < 0).any())
                    self.assertGreater(float((change > 0).mean()), .8)
                    np.testing.assert_array_equal(z[:, len(ENDOCRINE):], m.result.z[:, len(ENDOCRINE):])

    def test_an_added_or_removed_cd8a_t_cell_changes_the_score_by_the_five_immune_normal_scores(self):
        """One cell more or fewer also changes the cell total, so the other four immune fractions move the other
        way. The score follows the sum of the five changes and is not monotone in the cell count: where the
        class's own normal score moves less than the other four together, the score moves against the change."""
        m = fitted('main')
        first = len(ENDOCRINE)
        own = first + IMMUNE.index('CD8a Tcell')
        others = [first + k for k in range(len(IMMUNE)) if first + k != own]
        for step in (1, -1):
            with self.subTest(step=step):
                valid, z, score = self.immune_change('CD8a Tcell', step, step)
                moved = (z - m.result.z)[valid] * step
                change = (score - m.result.score)[valid] * step
                self.assertGreater(len(change), 100)
                np.testing.assert_allclose(change, moved[:, first:].sum(1) / (2 * m.result.scale[1]),
                                           rtol=0, atol=1.1e-9)
                against = change < 0
                self.assertTrue(against.any())
                self.assertLess(float(against.mean()), .05)
                self.assertGreater(float((change > 0).mean()), .5)
                self.assertTrue((moved[against, own] < -moved[against][:, others].sum(1)).all())

    def test_an_added_or_removed_immune_cell_moves_its_own_normal_score_one_way_and_the_other_four_the_other(self):
        base = fitted('main').result.z
        for j, name in enumerate(IMMUNE):
            others = [len(ENDOCRINE) + k for k in range(len(IMMUNE)) if k != j]
            for step in (1, -1):
                with self.subTest(immune_class=name, step=step):
                    valid, z, _ = self.immune_change(name, step, step)
                    moved = (z - base)[valid] * step
                    self.assertTrue((moved[:, len(ENDOCRINE) + j] >= 0).all())
                    self.assertTrue((moved[:, others] <= 0).all())
                    self.assertTrue((moved[:, :len(ENDOCRINE)] == 0).all())
                    self.assertTrue((moved[:, len(ENDOCRINE) + j] > 0).any() and (moved[:, others] < 0).any())

    def test_one_cell_called_an_immune_class_at_the_same_cell_total_never_lowers_the_score(self):
        base = fitted('main').result.score
        for name in IMMUNE:
            for step in (1, -1):            # a cell outside the nine inputs called this class, then the reverse
                with self.subTest(immune_class=name, step=step):
                    valid, _, score = self.immune_change(name, step, 0)
                    change = (score - base)[valid] * step
                    self.assertGreater(len(change), 50)
                    self.assertFalse((change < 0).any())
                    self.assertGreater(float((change > 0).mean()), .8)

    def test_the_largest_one_cell_shift_is_the_largest_change_of_pseudotime(self):
        m = fitted('main')
        cohort, fit = m.cohort, m.fit
        largest, summary = producer.one_cell_shift(fit, m.result, m.pseudotime)

        def shift(valid, score):
            """Pseudotime of each changed object among the unchanged others, minus its fitted pseudotime."""
            below = (m.result.score[None, :] < score[:, None]).astype(float)
            level = (m.result.score[None, :] == score[:, None]).astype(float)
            np.fill_diagonal(below, 0)
            np.fill_diagonal(level, 0)
            return np.where(valid, below @ fit.w + .5 * (level @ fit.w) + .5 * fit.w - m.pseudotime, np.nan)

        changes = {}
        for name in IMMUNE:
            for step, word in ((1, 'added'), (-1, 'removed')):
                valid, _, score = self.immune_change(name, step, step)
                changes[f'one {name} {word}'] = shift(valid, score)
        for j, name in enumerate(ENDOCRINE[1:], 1):
            for source, target, label in ((0, j, f'one Beta cell called {name}'),
                                          (j, 0, f'one {name} called Beta cell')):
                valid = cohort.endocrine[:, source] >= (2 if source == 0 else 1)      # one beta cell always stays
                endocrine = cohort.endocrine.copy()
                endocrine[valid, source] -= 1
                endocrine[valid, target] += 1
                changes[label] = shift(valid, self.rescored(endocrine=endocrine)[1])
        self.assertEqual(set(summary), set(changes))
        self.assertEqual(len(changes), 16)
        np.testing.assert_allclose(largest, np.nanmax(np.abs(np.column_stack(list(changes.values()))), axis=1),
                                   rtol=0, atol=1e-12)
        for label, change in changes.items():
            self.assertEqual(summary[label]['n_objects'], int(np.isfinite(change).sum()))
            self.assertAlmostEqual(summary[label]['median_change'], float(np.nanmedian(change)), places=12)
        self.assertTrue((largest >= 0).all() and (largest < 1).all())
        self.assertGreater(float(np.median(largest)), .05)


class FlagTest(unittest.TestCase):
    def test_objects_outside_the_size_range_of_the_reference(self):
        m = fitted('main')
        labels = np.where(np.isin(m.cohort.donors, ('6102', '6104')), 'ND', 'T1D')     # two small reference donors
        fit = producer.Fit(m.cohort, donor_status=labels)
        got = producer.outside_reference_size(fit)
        reference = np.isin(m.cohort.donor, ('6102', '6104'))
        for key, size in (('endocrine_cells', m.cohort.n_endocrine), ('all_cells', m.cohort.n_cells)):
            want = (size < size[reference].min()) | (size > size[reference].max())
            np.testing.assert_array_equal(got[key], want)
            self.assertTrue(want.any() and not want[reference].any())

    def test_flags_of_a_build(self):
        objects, flags = built('small')['objects'], built('small')['ready']['flags']
        nd = objects.donor_status == 'ND'
        outside = ~objects.n_endocrine.between(objects.n_endocrine[nd].min(), objects.n_endocrine[nd].max()) | \
            ~objects.n_cells.between(objects.n_cells[nd].min(), objects.n_cells[nd].max())
        np.testing.assert_array_equal(objects.outside_nd_size_range, outside)
        np.testing.assert_array_equal(objects.few_endocrine_cells, objects.n_endocrine <= 2)
        self.assertEqual(flags['few_endocrine_cells'], int((objects.n_endocrine <= 2).sum()))
        self.assertEqual(flags['outside_nd_size_range'], int(outside.sum()))
        self.assertGreater(flags['few_endocrine_cells'], 0)
        self.assertTrue(((objects.one_cell_shift >= 0) & (objects.one_cell_shift < 1)).all())
        self.assertAlmostEqual(flags['median_one_cell_shift'], float(objects.one_cell_shift.median()), places=12)


# ------------------------------------------------------------------------------------------------------- guards

class GuardTest(unittest.TestCase):
    LIMITS = {
        'leave_one_donor_out_min_spearman': ('>=', .98), 'leave_one_donor_out_max_object_change': ('<=', .20),
        'leave_one_donor_out_max_p95_change': ('<=', .08), 'leave_one_input_out_min_spearman': ('>=', .90),
        'largest_input_share': ('<=', .25), 'reference_donor_size_spearman_abs_mean': ('<=', .10),
        'no_effect_rejection_rate': ('<=', .08), 'no_effect_status_median_min': ('>=', .47),
        'no_effect_status_median_max': ('<=', .53), 'no_effect_size_class_min': ('>=', .45),
        'no_effect_size_class_max': ('<=', .55), 'variant_min_spearman': ('>=', .95), 'tail_min_donors': ('>=', 5),
        'tail_max_donor_share': ('<=', .50)}
    LOOSE = {name: (rule, -np.inf if rule == '>=' else np.inf) for name, (rule, _) in LIMITS.items()}

    def test_the_size_classes_start_at_two_endocrine_cells(self):
        # Owner, 2026-12-07: no Islet or Cluster holds a single QC-passing endocrine intra cell, so the size guard
        # covers six classes from two cells up; an empty one-cell class would leave its minimum and maximum NaN.
        self.assertEqual([name for name, _, _ in producer.SIZE_CLASSES], ['2', '3-5', '6-10', '11-30', '31-100', '>100'])
        bounds = [(lo, hi) for _, lo, hi in producer.SIZE_CLASSES]
        self.assertEqual(bounds[0][0], 2)
        self.assertTrue(all(hi + 1 == lo for (_, hi), (lo, _) in zip(bounds, bounds[1:])))
        self.assertEqual(bounds[-1][1], np.inf)
        simulation = built('small')['ready']['no_effect_simulation']
        self.assertEqual(list(simulation['mean_pseudotime_by_endocrine_count']),
                         [name for name, _, _ in producer.SIZE_CLASSES])

    def test_the_fourteen_limits(self):
        self.assertEqual(list(producer.LIMITS.items()), list(self.LIMITS.items()))

    def test_each_limit_fails_just_outside_and_passes_at_and_just_inside(self):
        at = {name: limit for name, (_, limit) in self.LIMITS.items()}
        self.assertTrue(all(guard['passed'] for guard in producer.evaluate(at).values()))
        for name, (rule, limit) in self.LIMITS.items():
            out = -1 if rule == '>=' else 1
            if isinstance(limit, int):
                outside, inside = limit + out, limit - out
            else:
                outside, inside = np.nextafter(limit, out * np.inf), np.nextafter(limit, -out * np.inf)
            with self.subTest(guard=name):
                result = producer.evaluate(at | {name: outside})
                self.assertEqual([key for key, guard in result.items() if not guard['passed']], [name])
                self.assertEqual(result[name], dict(value=outside, rule=f'{rule} {limit}', passed=False))
                self.assertTrue(producer.evaluate(at | {name: inside})[name]['passed'])
                self.assertFalse(producer.evaluate(at | {name: np.nan})[name]['passed'])

    def test_each_guard_reads_its_statistic_of_the_record(self):
        ready = built('small')['ready']
        donors, simulation, tails = ready['leave_one_donor_out'], ready['no_effect_simulation'], ready['tails'].values()
        reference_size = [row['spearman_endocrine_count'] for row in ready['size_association_within_donor']
                          if row['donor_status'] == 'ND']
        want = {
            'leave_one_donor_out_min_spearman': min(row['spearman'] for row in donors),
            'leave_one_donor_out_max_object_change': max(row['max_object_change'] for row in donors),
            'leave_one_donor_out_max_p95_change': max(row['p95_object_change'] for row in donors),
            'leave_one_input_out_min_spearman': min(ready['leave_one_input_out_spearman'].values()),
            'largest_input_share': max(ready['input_share_of_score_variance'].values()),
            'reference_donor_size_spearman_abs_mean': abs(sum(reference_size) / len(reference_size)),
            'no_effect_rejection_rate': simulation['rejection_rate'],
            'no_effect_status_median_min': min(simulation['mean_donor_median_by_status'].values()),
            'no_effect_status_median_max': max(simulation['mean_donor_median_by_status'].values()),
            'no_effect_size_class_min': min(simulation['mean_pseudotime_by_endocrine_count'].values()),
            'no_effect_size_class_max': max(simulation['mean_pseudotime_by_endocrine_count'].values()),
            'variant_min_spearman': min(variant['spearman'] for variant in ready['setting_variants'].values()),
            'tail_min_donors': min(tail['n_donors'] for tail in tails),
            'tail_max_donor_share': max(tail['largest_donor_share'] for tail in tails)}
        self.assertEqual(list(ready['guards']), list(want))
        self.assertEqual(len(reference_size), sum(status == 'ND' for _, status, _ in SMALL))
        for name, value in want.items():
            guard, (rule, limit) = ready['guards'][name], self.LIMITS[name]
            self.assertTrue(np.isfinite(value), name)
            self.assertAlmostEqual(guard['value'], value, places=12, msg=name)
            self.assertEqual(guard['passed'], value >= limit if rule == '>=' else value <= limit, name)
            self.assertEqual(guard['rule'], f'{rule} {limit}')

    def run_main(self, limits):
        """A whole run from a feature file with other limits. Returns the exit code, the output and the hashes."""
        with tempfile.TemporaryDirectory() as directory:
            source, out, printed = Path(directory) / 'features.csv', Path(directory) / 'out', io.StringIO()
            table('small').to_csv(source, index=False)
            with mock.patch.dict(producer.LIMITS, limits), contextlib.redirect_stdout(printed):
                code = producer.main(['--features', str(source), '--out', str(out), '--draws', str(DRAWS),
                                      '--simulations', str(DRAWS), '--workers', '1'])
            names = sorted(path.name for path in out.iterdir())

            def strict(constant):
                raise ValueError(f'{constant} in balanced_ready.json')

            return SimpleNamespace(
                code=code, lines=printed.getvalue().splitlines(), names=names,
                ready=json.loads((out / 'balanced_ready.json').read_text(), parse_constant=strict),
                hashes={name: sha256((out / name).read_bytes()).hexdigest() for name in names},
                source=sha256(source.read_bytes()).hexdigest(),
                objects=pd.read_csv(out / 'balanced_object_scores.csv', float_precision='round_trip'),
                donors=pd.read_csv(out / 'balanced_donors.csv'), features=pd.read_csv(out / 'balanced_features.csv'))

    def test_main_returns_zero_and_writes_the_record_when_every_guard_is_inside(self):
        run = self.run_main(self.LOOSE)
        self.assertEqual(run.code, 0)
        self.assertEqual(run.lines[-1], 'guards passed')
        self.assertEqual(run.names, ['balanced_donors.csv', 'balanced_features.csv', 'balanced_object_scores.csv',
                                     'balanced_ready.json'])
        ready = run.ready
        self.assertEqual(ready['method'], 'nd_reference_balanced_percentile')
        self.assertTrue(ready['passed'])
        self.assertTrue(all(guard['passed'] for guard in ready['guards'].values()))
        self.assertEqual(ready['features_sha256'], run.source)
        self.assertEqual(ready['producer_sha256'], sha256(Path(producer.__file__).read_bytes()).hexdigest())
        self.assertEqual(ready['files'], {name: run.hashes[name] for name in run.names if name.endswith('.csv')})
        self.assertEqual((len(run.objects), len(run.donors), len(run.features)), (ready['n_fitted'], len(SMALL), 30))
        built_objects = built('small')['objects']
        np.testing.assert_array_equal(run.objects.object_uuid, built_objects.object_uuid)
        for column in ('score', 'pseudotime', 'score_endocrine', 'score_immune', 'donor_weight', 'one_cell_shift'):
            np.testing.assert_array_equal(run.objects[column], built_objects[column])

    def test_main_returns_one_and_names_the_guards_outside_their_limits(self):
        run = self.run_main(self.LOOSE | {'largest_input_share': ('<=', 0.), 'tail_min_donors': ('>=', 1000)})
        self.assertEqual(run.code, 1)
        self.assertEqual(run.lines[-1], 'GUARDS OUTSIDE THEIR LIMITS: largest_input_share, tail_min_donors')
        self.assertFalse(run.ready['passed'])
        self.assertEqual([name for name, guard in run.ready['guards'].items() if not guard['passed']],
                         ['largest_input_share', 'tail_min_donors'])
        self.assertEqual(run.ready['guards']['tail_min_donors']['rule'], '>= 1000')
        self.assertEqual(run.ready['files'], {name: run.hashes[name] for name in run.names if name.endswith('.csv')})
        self.assertEqual(producer.LIMITS, self.LIMITS)          # the changed limits lasted for that run only


class RankTieTest(unittest.TestCase):
    """Donor medians equal in exact arithmetic rank as ties, even when rounding error splits them (2026-12-07)."""
    LABELS = np.array(['ND', 'ND', 'ND', 'Aab+', 'Aab+', 'Aab+', 'T1D', 'T1D', 'T1D'])
    TIED = np.array([-0.40, -0.33342937840984227, -0.30, -0.34090021705921475, -0.20, -0.10,
                     -0.3409002170592148, -0.25, -0.05])

    def test_a_split_of_one_unit_in_the_last_place_is_a_tie(self):
        split = self.TIED.copy()
        split[6] = np.nextafter(split[3], 0.0)           # the T1D median one unit above the Aab+ one
        self.assertNotEqual(split[3], split[6])
        groups = lambda values: [values[self.LABELS == s] for s in producer.STATUSES]
        exact = self.TIED.copy()
        exact[6] = exact[3]
        self.assertNotAlmostEqual(stats.kruskal(*groups(split)).statistic, stats.kruskal(*groups(exact)).statistic, 6)
        self.assertEqual(producer.kruskal(split, self.LABELS), float(stats.kruskal(*groups(exact)).statistic))
        self.assertEqual(producer.kruskal(split, self.LABELS), producer.kruskal(exact, self.LABELS))
        order = producer.status_order(self.LABELS)
        self.assertEqual(producer.spearman(order, producer.ranked(split)), producer.spearman(order, exact))

    def test_values_apart_at_the_score_precision_stay_apart(self):
        apart = self.TIED.copy()
        apart[6] = apart[3] + 10.0 ** -producer.DECIMALS
        self.assertEqual(len(np.unique(producer.ranked(apart))), len(apart))


class LeaveOneOutTest(unittest.TestCase):
    def test_one_row_per_donor(self):
        m = fitted('main')
        rows = producer.leave_one_donor_out(m.cohort, m.result, dict(neighbours=200, exact_max=3))
        self.assertEqual(list(rows.omitted_donor), [str(case) for case, _, _ in MAIN])
        self.assertEqual(list(rows.donor_status), [status for _, status, _ in MAIN])
        self.assertEqual(list(rows.n_remaining), [len(m.cohort) - n for _, _, n in MAIN])
        self.assertTrue((rows.spearman.between(.5, 1) & (rows.spearman < 1)).all())
        self.assertTrue(((rows.p95_object_change > 0) & (rows.p95_object_change <= rows.max_object_change)).all())
        self.assertTrue((rows.objects_moved_over_0_10 <= rows.objects_moved_over_0_05).all())
        rows = rows.set_index('omitted_donor')
        for case in (6002, 6103):                       # a reference donor and another donor, refitted as written
            without = written_method(m.table[m.table.case_id != case])
            remaining = m.result.score[m.cohort.donor != str(case)]
            change = np.abs(without.pseudotime - mid_percentile(remaining, without.w))
            row = rows.loc[str(case)]
            self.assertAlmostEqual(row.spearman, rank_correlation(without.score, remaining), places=9)
            self.assertAlmostEqual(row.max_object_change, float(change.max()), places=9)
            self.assertAlmostEqual(row.p95_object_change, float(np.percentile(change, 95)), places=9)
            self.assertEqual(row.objects_moved_over_0_05, int((change > .05).sum()))
            self.assertEqual(row.objects_moved_over_0_10, int((change > .10).sum()))

    def test_one_entry_per_input(self):
        m, w = fitted('main'), written('main')
        got = producer.leave_one_input_out(m.fit, m.result)
        self.assertEqual(list(got), list(INPUTS))
        for j, name in enumerate(INPUTS):
            halves, _ = half_scores(w.z, w.centre, w.w, [k for k in range(len(INPUTS)) if k != j])
            self.assertAlmostEqual(got[name], rank_correlation(np.round(halves.mean(1), 9), w.score), places=9)
            self.assertTrue(.5 < got[name] < 1)

    def test_setting_variants_refit_as_named(self):
        m = fitted('main')
        got = producer.variants(m.cohort, m.result)
        named = {'150 neighbours': dict(neighbours=150), '300 neighbours': dict(neighbours=300),
                 'exact matching up to 2 endocrine cells': dict(exact_max=2),
                 'exact matching up to 5 endocrine cells': dict(exact_max=5),
                 'no exact matching': dict(exact_max=0),
                 'size is the cell count only': dict(with_area=False),
                 'z-score in place of the percentile': dict(zscore=True),
                 'immune fractions of typed cells': dict(immune='typed'),
                 'immune cells in peri only': dict(immune='peri')}
        self.assertEqual(list(got), list(named))
        for name, settings in named.items():
            with self.subTest(variant=name):
                other = written_method(m.table, **settings)
                medians = pd.Series(other.pseudotime).groupby(other.donor).median()
                status = other.t.donor_status.groupby(other.donor).first()
                self.assertAlmostEqual(got[name]['spearman'], rank_correlation(other.score, m.result.score), places=9)
                self.assertAlmostEqual(got[name]['kruskal_wallis_h'], kruskal_wallis(medians, status), places=9)
                self.assertTrue(.5 < got[name]['spearman'] < 1)

    def test_the_record_of_a_build_holds_both_tables(self):
        ready = built('small')['ready']
        self.assertEqual([row['omitted_donor'] for row in ready['leave_one_donor_out']],
                         [str(case) for case, _, _ in SMALL])
        self.assertEqual(list(ready['leave_one_input_out_spearman']), list(INPUTS))

    def test_input_shares_split_the_donor_weighted_variance_of_the_score(self):
        ready, w = built('small')['ready'], written('small')
        signed = (w.z - w.centre) * DIRECTION / np.repeat(w.scale, (len(ENDOCRINE), len(IMMUNE))) / 2
        total = signed.sum(1)
        np.testing.assert_allclose(total, w.halves.mean(1), rtol=0, atol=1e-12)
        deviation = total - (w.w * total).sum()
        shares = [(w.w * (signed[:, j] - (w.w * signed[:, j]).sum()) * deviation).sum() / (w.w * deviation ** 2).sum()
                  for j in range(len(INPUTS))]
        self.assertEqual(list(ready['input_share_of_score_variance']), list(INPUTS))
        np.testing.assert_allclose(list(ready['input_share_of_score_variance'].values()), shares, rtol=0, atol=1e-9)
        self.assertAlmostEqual(sum(shares), 1., places=12)


# ------------------------------------------------------------------------------------------------ feature tests

class FeatureTestsTest(unittest.TestCase):
    def assert_same_test(self, got, want):
        """`got`, a feature row or the producer's across-donor result, holds the written test `want`."""
        self.assertEqual((got['n_donors'], got['n_t1d_donors'], bool(got['estimable'])),
                         (want['n_donors'], want['n_t1d_donors'], want['estimable']))
        if want['estimable']:
            self.assertEqual(got['n_donors_same_sign'], want['n_donors_same_sign'])
            self.assertAlmostEqual(got['median_partial_r'], want['median_partial_r'], places=9)
            self.assertAlmostEqual(got['p_value'], want['p_value'], places=12)

    def test_twenty_one_applicable_and_nine_input_rows(self):
        rows = feature_rows()
        self.assertEqual(list(rows.columns), [
            'feature', 'source_class', 'region', 'role', 'target', 'denominator', 'percent_objects_present',
            'n_donors', 'n_t1d_donors', 'estimable', 'median_partial_r', 'n_donors_same_sign', 'p_value', 'q_value',
            'reason_not_estimable'])
        self.assertEqual(rows.role.value_counts().to_dict(), {'applicable': 21, 'input': 9})
        applicable = rows[rows.role == 'applicable']
        self.assertEqual(list(applicable.feature), [f'{name} [{region}]' for region in REGIONS for name in APPLICABLE])
        self.assertEqual(list(applicable.region), [region for region in REGIONS for _ in APPLICABLE])
        self.assertEqual(list(applicable.source_class), list(APPLICABLE) * 3)
        self.assertEqual(set(applicable.target), {'score'})
        self.assertEqual(list(applicable.denominator), [f'{region} cells outside the five immune input classes'
                                                        for region in REGIONS for _ in APPLICABLE])
        self.assertEqual(list(rows.feature[rows.role == 'input']), [f'{name} [input]' for name in INPUTS])

    def test_every_row_is_ranked_and_tested_as_written(self):
        m, want = fitted('main'), written_feature_rows()
        rows = feature_rows().set_index('feature')
        self.assertEqual(list(rows.index), list(want))
        for feature, written_row in want.items():
            with self.subTest(feature=feature):
                row = rows.loc[feature]
                if row.role == 'applicable':
                    value, defined = producer.feature_normal_score(m.fit, written_row['count'],
                                                                   written_row['denominator'])
                    self.assertTrue(defined.all())
                    np.testing.assert_allclose(value, written_row['value'], rtol=0, atol=1e-9)
                self.assert_same_test(row, written_row)
                self.assertAlmostEqual(row.percent_objects_present, written_row['percent_objects_present'], places=9)
        estimable = rows.estimable.groupby(rows.role).sum()
        self.assertGreaterEqual(estimable['applicable'], 6)
        self.assertGreaterEqual(estimable['input'], 5)
        for region in ('peri', 'intra+peri'):
            self.assertTrue(rows.estimable[(rows.role == 'applicable') & (rows.region == region)].any())

    def test_an_input_is_tested_against_the_other_half_only(self):
        w, want = written('main'), written_feature_rows()
        inputs = feature_rows()[feature_rows().role == 'input'].set_index('source_class')
        self.assertEqual(inputs.target.to_dict(), {name: 'score_immune' if name in ENDOCRINE else 'score_endocrine'
                                                   for name in INPUTS})
        self.assertEqual(inputs.region.to_dict(), {name: 'intra' if name in ENDOCRINE else 'intra+peri'
                                                   for name in INPUTS})
        self.assertEqual(inputs.denominator.to_dict(), {name: 'typed intra endocrine cells' if name in ENDOCRINE
                                                        else 'all intra + peri cells' for name in INPUTS})
        tested = [name for name in INPUTS if inputs.estimable[name]]
        self.assertGreaterEqual(len(tested), 5)
        for name in tested:                 # the own half holds the input, so it gives another correlation
            j, row = INPUTS.index(name), inputs.loc[name]
            present = want[f'{name} [input]']['count'] > 0
            self.assertAlmostEqual(row.median_partial_r, want[f'{name} [input]']['median_partial_r'], places=9)
            own_half = written_donor_test(w, w.z[:, j], present, w.halves[:, 0 if name in ENDOCRINE else 1])
            whole = written_donor_test(w, w.z[:, j], present, w.score)
            self.assertGreater(abs(own_half['median_partial_r'] - row.median_partial_r), .2)
            self.assertGreater(abs(whole['median_partial_r'] - row.median_partial_r), .1)

    def test_an_object_without_a_denominator_is_left_out(self):
        m, w = fitted('main'), written('main')
        peri = written_feature_rows()['Acinar cell [peri]']
        for step in (9, 2):                 # with every second object left out, some sets have under 200 members
            with self.subTest(left_out_every=step):
                empty = np.arange(len(w.uuid)) % step == 0
                count, denominator = np.where(empty, 0., peri['count']), np.where(empty, 0., peri['denominator'])
                value, defined = producer.feature_normal_score(m.fit, count, denominator)
                np.testing.assert_array_equal(defined, ~empty)
                want = written_feature_score(w, count, denominator)
                self.assertTrue(np.isnan(want[empty]).all())
                np.testing.assert_allclose(value[defined], want[defined], rtol=0, atol=1e-9)
                self.assertFalse(np.allclose(value[defined], peri['value'][defined], rtol=0, atol=1e-3))
                got = producer._across_donors(m.cohort, value, count > 0, m.result.score, defined)
                written_test = written_donor_test(w, want, count > 0, w.score)
                self.assertEqual(written_test['estimable'], step == 9)
                self.assert_same_test(got, written_test)

    def test_only_cell_classes_with_a_role_are_tested(self):
        rows, features = feature_rows(), table('main')
        self.assertEqual(set(rows.source_class), set(APPLICABLE) | set(INPUTS))
        for name in UNTYPED + GENERIC:                  # counted in the table, never a feature
            self.assertGreater(int(features[f'n_core_{name}'].sum() + features[f'n_peri_{name}'].sum()), 0)
            self.assertFalse(rows.feature.str.contains(name, regex=False).any())
        self.assertFalse(rows.feature.str.contains('mean|marker|intensity', case=False).any())
        roles = built('small')['ready']['feature_roles']
        self.assertEqual(roles['applicable'], list(APPLICABLE))
        self.assertEqual(roles['inputs'], list(INPUTS))
        self.assertEqual(set(roles['not_tested']), {'marker object means', 'INS intensity', 'Unresolved identity',
                                                    'Panel undetected', 'Endocrine, Immune, Vascular'})
        self.assertTrue(all(reason.strip() for reason in roles['not_tested'].values()))
        self.assertIn('other half of the score only', roles['test'])

    def test_a_class_in_no_object_is_not_estimable_and_says_why(self):
        rows = feature_rows()
        absent = rows[rows.source_class == 'Endothelium Lymphatic']
        self.assertEqual(len(absent), 3)
        self.assertTrue((absent.percent_objects_present == 0).all() and (absent.n_donors == 0).all())
        self.assertFalse(absent.estimable.any())
        statistics = ['median_partial_r', 'n_donors_same_sign', 'p_value', 'q_value']
        self.assertTrue(rows.loc[~rows.estimable, statistics].isna().all().all())
        self.assertFalse(rows.loc[rows.estimable, statistics].isna().any().any())
        self.assertEqual(set(absent.reason_not_estimable), {NOT_ESTIMABLE})
        np.testing.assert_array_equal(rows.estimable, rows.n_donors >= 10)
        self.assertEqual(set(rows.reason_not_estimable[rows.estimable]), {''})
        self.assertEqual(set(rows.reason_not_estimable[~rows.estimable]), {NOT_ESTIMABLE})
        self.assertTrue(((rows.n_donors > 0) & ~rows.estimable).any())     # present, but in too few donors

    def test_benjamini_hochberg_q_values(self):
        rows = feature_rows()
        estimable = rows[rows.estimable].sort_values('p_value')
        p, q = estimable.p_value.to_numpy(), estimable.q_value.to_numpy()
        self.assertGreaterEqual(len(p), 10)
        self.assertTrue((q >= p).all() and (q <= 1).all())
        self.assertTrue((np.diff(q) >= 0).all())
        want = [min(1., min(p[k] * len(p) / (k + 1) for k in range(i, len(p)))) for i in range(len(p))]
        np.testing.assert_allclose(q, want, rtol=0, atol=1e-12)
        self.assertTrue(rows.q_value[~rows.estimable].isna().all())


class CalibrationTest(unittest.TestCase):
    def test_classes_drawn_apart_from_the_score_reject_at_most_eight_per_cent(self):
        m = fitted('null')
        cohort, t = m.cohort, m.cohort.table
        self.assertEqual((len(cohort.donors), len(cohort)), (14, sum(n for _, _, n in NULL)))
        rng = np.random.default_rng(SEED + 1)
        p_values = []
        for columns in REGIONS.values():
            denominator = sum((t[f'total_cells_{r}'] - t[[f'n_{r}_{x}' for x in IMMUNE]].sum(1)).to_numpy(float)
                              for r in columns)
            for probability in (.03, .1, .3) * 34:
                count = rng.binomial(denominator.astype(int), probability).astype(float)
                value, defined = producer.feature_normal_score(m.fit, count, denominator)
                row = producer._across_donors(cohort, value, count > 0, m.result.score, defined)
                if row['estimable']:
                    p_values.append(row['p_value'])
        p_values = np.array(p_values)
        self.assertGreaterEqual(len(p_values), 200)
        rejected = float((p_values < .05).mean())
        self.assertLessEqual(rejected, .08, f'{rejected:.3f} of {len(p_values)} classes have p < 0.05')


# ---------------------------------------------------------------------------------------------- the build's tables

class BuildTest(unittest.TestCase):
    def test_object_table(self):
        objects, cohort = built('small')['objects'], fitted('small').cohort
        self.assertEqual(list(objects.columns), [
            'object_uuid', 'case_id', 'donor_status', 'object_class', 'n_endocrine', 'n_cells', 'area_um2',
            'donor_weight', 'z_beta', 'z_alpha', 'z_delta', 'z_chga', 'z_cd8a_t', 'z_cd4_t', 'z_b',
            'z_macrophage_gal3_pos', 'z_macrophage_gal3_neg', 'score_endocrine', 'score_immune', 'score',
            'pseudotime', 'one_cell_shift', 'few_endocrine_cells', 'outside_nd_size_range'])
        self.assertEqual(list(objects.object_uuid), list(cohort.uuid))
        self.assertEqual(len(objects), sum(n for _, _, n in SMALL))
        np.testing.assert_array_equal(objects.score, fitted('small').result.score)
        np.testing.assert_array_equal(objects.pseudotime, fitted('small').pseudotime)
        np.testing.assert_array_equal(objects.score, np.round((objects.score_endocrine + objects.score_immune) / 2, 9))
        np.testing.assert_allclose(objects.groupby('case_id').donor_weight.sum(), 1 / len(SMALL), rtol=0, atol=1e-12)
        self.assertFalse(objects.isna().any().any())

    def test_donor_table(self):
        b, features = built('small'), table('small')
        donors, objects = b['donors'].set_index('case_id'), b['objects']
        self.assertEqual(list(donors.index), [case for case, _, _ in SMALL])
        eligible = features[features.eligible_pair_current].groupby('case_id').size()
        for case, status, n in SMALL:
            row, mine = donors.loc[case], objects[objects.case_id == case]
            self.assertEqual((row.donor_status, row.n_objects, row.n_eligible_objects), (status, n, eligible[case]))
            self.assertEqual(row.n_eligible_objects, n + DROPPED)       # rows with a pair but no beta cell
            self.assertAlmostEqual(row.retained_share, n / (n + DROPPED), places=12)
            for column, source, q in (('median_pseudotime', 'pseudotime', .5), ('q25_pseudotime', 'pseudotime', .25),
                                      ('q75_pseudotime', 'pseudotime', .75), ('median_score', 'score', .5),
                                      ('median_score_endocrine', 'score_endocrine', .5),
                                      ('median_score_immune', 'score_immune', .5)):
                self.assertAlmostEqual(row[column], float(mine[source].quantile(q)), places=12)

    def test_tails_and_relabelling_record(self):
        ready, objects, donors = built('small')['ready'], built('small')['objects'], built('small')['donors']
        for name, rows in (('highest_5_percent', objects.pseudotime >= .95),
                           ('lowest_5_percent', objects.pseudotime <= .05)):
            share = objects[rows].groupby('case_id').donor_weight.sum()
            tail = ready['tails'][name]
            self.assertEqual((tail['n_objects'], tail['n_donors']), (int(rows.sum()), len(share)))
            self.assertAlmostEqual(tail['largest_donor_share'], float(share.max() / share.sum()), places=12)
            self.assertGreater(tail['n_objects'], 0)
        h = kruskal_wallis(donors.median_pseudotime, donors.donor_status)
        relabelling = ready['relabelling_test']
        self.assertAlmostEqual(relabelling['kruskal_wallis_h']['observed'], h, places=9)
        self.assertAlmostEqual(ready['disease_states']['kruskal_wallis_h'], h, places=9)
        self.assertEqual((relabelling['draws'], ready['no_effect_simulation']['draws']), (DRAWS, DRAWS))
        for name in ('kruskal_wallis_h', 'status_order_spearman', 'kruskal_wallis_h_endocrine_half',
                     'kruskal_wallis_h_immune_half'):
            reached = relabelling[name]['draws_reaching_observed']
            self.assertTrue(0 <= reached <= DRAWS)
            self.assertAlmostEqual(relabelling[name]['p_value'], (reached + 1) / (DRAWS + 1), places=12)

    def test_ready_record(self):
        ready, m = built('small')['ready'], fitted('small')
        self.assertEqual(ready['method'], 'nd_reference_balanced_percentile')
        by_status = {status: sum(n for _, s, n in SMALL if s == status) for status in ('ND', 'Aab+', 'T1D')}
        self.assertEqual((ready['n_fitted'], ready['n_donors'], ready['n_reference_objects']),
                         (sum(by_status.values()), len(SMALL), by_status['ND']))
        self.assertEqual(ready['n_reference_donors'], sum(status == 'ND' for _, status, _ in SMALL))
        self.assertEqual(ready['fitted_by_status'], by_status)
        settings = ready['settings']
        self.assertEqual({key: settings[key] for key in settings if key != 'inputs'}, dict(
            neighbours=200, exact_endocrine_count_up_to=3, exact_minimum_reference=30, percentile_limits=[.001, .999],
            normal_score_limit=3., score_decimals=9, reference_status='ND', seed=SEED, relabelling_draws=DRAWS,
            simulations=DRAWS))
        keys = ('beta', 'alpha', 'delta', 'chga', 'cd8a_t', 'cd4_t', 'b', 'macrophage_gal3_pos', 'macrophage_gal3_neg')
        self.assertEqual([{k: v for k, v in entry.items() if k != 'reference_mean'} for entry in settings['inputs']],
                         [dict(source_class=name, column=f'z_{key}', direction=-1 if name == 'Beta cell' else 1,
                               half='endocrine' if name in ENDOCRINE else 'immune') for name, key in zip(INPUTS, keys)])
        np.testing.assert_allclose([entry['reference_mean'] for entry in settings['inputs']],
                                   (m.fit.w_reference[:, None] * m.result.z).sum(0), rtol=0, atol=1e-12)
        self.assertEqual(list(ready['half_scales']), ['endocrine', 'immune'])
        self.assertEqual(list(ready['guards']), list(GuardTest.LIMITS))
        self.assertEqual(ready['passed'], all(guard['passed'] for guard in ready['guards'].values()))
        self.assertEqual(len(ready['setting_variants']), 9)
        self.assertIsNone(ready['display_graph'])


if __name__ == '__main__':
    unittest.main()
