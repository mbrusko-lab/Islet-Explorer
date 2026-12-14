#!/usr/bin/env python3
"""balanced_pseudotime.py -- the v33 pseudotime of endocrine objects with at least one intra beta cell.

An explicit score with fixed donor and feature weights. No graph and no root object.

Objects: Islets and Clusters with `eligible_pair_current` and at least one typed intra beta cell. No cell minimum.

Inputs, nine fractions in two halves with a pre-set direction:
  endocrine composition, intra -- Beta (lower = later); Alpha, Delta, CHGA+ hormone-negative (higher = later);
      shares of the typed intra endocrine cells;
  immune cells, intra + peri (0-20 um) -- CD8a T, CD4 T, B, Macrophage LGALS3+, Macrophage LGALS3- (higher =
      later); fractions of all cells in the two regions.

Reference: the ND donors, each with the same total weight. An ND object is compared with the other ND donors only.

Size matching: each input of each object is ranked among the 200 reference objects nearest in (log cell count of the
input's denominator, log intra area), both standardized over the fitted objects, nearest first, ties by object UUID.
An object with at most three intra endocrine cells has its endocrine inputs ranked among the reference objects with
exactly that count when at least 30 exist. The donor-weighted mid-rank percentile (ties count half, limited to
0.001-0.999) becomes a normal score (limited to +-3) and is centred on the ND mean.

Score: in each half the signed normal scores are summed and divided by the half's donor-weighted SD over all donors
(every donor has the same total weight). The score is the mean of the two halves, rounded to nine decimals; 0 is the
ND mean. Pseudotime is the donor-weighted percentile of the score (ties share the mid value), 0-1.

Diagnosis is used once, to name the reference donors. Direction, weights and order do not use it. The score is a
cross-sectional ordering; it does not establish chronology.

Display graph (`--graph`, needs scanpy): a 15-nearest-neighbour graph (Euclidean) on the two half-scores, Leiden at
resolution 1, PAGA and a PAGA-initialised ForceAtlas2 layout, on one thread. It draws the score's own two components
in two dimensions; it does not order the objects and is not evidence for the score.

    python data/generation/uniform/balanced_pseudotime.py --features barlow_islet_features.csv --out <dir> [--graph]
writes balanced_object_scores.csv, balanced_donors.csv, balanced_features.csv and balanced_ready.json, and exits
non-zero when a rebuild guard is outside its limit.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
from dataclasses import dataclass
from hashlib import sha256
from importlib.metadata import version
from multiprocessing import get_context
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from scipy.special import ndtri

METHOD = 'nd_reference_balanced_percentile'
ENDOCRINE = ('Beta cell', 'Alpha cell', 'Delta cell', 'CHGA+ hormone-negative')
ENDOCRINE_SIGN = (-1., 1., 1., 1.)
IMMUNE = ('CD8a Tcell', 'CD4 Tcell', 'B cell', 'Macrophage_LGALS3+', 'Macrophage_LGALS3-')
IMMUNE_SIGN = (1., 1., 1., 1., 1.)
INPUTS = ENDOCRINE + IMMUNE
INPUT_KEYS = ('beta', 'alpha', 'delta', 'chga', 'cd8a_t', 'cd4_t', 'b', 'macrophage_gal3_pos', 'macrophage_gal3_neg')
SIGNS = np.array(ENDOCRINE_SIGN + IMMUNE_SIGN)
HALVES = ('endocrine', 'immune')
APPLICABLE = ('Acinar cell', 'Ductal cell', 'Endothelium Blood Vessel', 'Endothelium Lymphatic', 'Fibroblast',
              'Neural', 'Stromal')
NOT_TESTED = {
    'marker object means': 'The mean over intra cells is fixed largely by the input classes.',
    'INS intensity': 'Not acquired for quantitative comparison (owner, 2026-10-26).',
    'Unresolved identity': 'A disposition, not a cell class.',
    'Panel undetected': 'A disposition, not a cell class.',
    'Endocrine, Immune, Vascular': 'Generic labels without a subtype.',
}
REGIONS = {'intra': ('core',), 'peri': ('peri',), 'intra+peri': ('core', 'peri')}
STATUSES = ('ND', 'Aab+', 'T1D')
REFERENCE = 'ND'
UNTYPED = ('Unresolved identity', 'Panel undetected')

NEIGHBOURS = 200          # reference objects in a size-matched comparison set
EXACT_MAX = 3             # endocrine inputs: exact endocrine-count matching up to this many cells ...
EXACT_MIN = 30            # ... when at least this many reference objects have that count
P_CLIP = 1e-3
Z_CLIP = 3.
DECIMALS = 9
SEED = 20261204
CHUNKS = 40               # fixed, so the random draws do not depend on the number of workers
MIN_OBJECTS, MIN_PRESENT, MIN_DONORS = 15, 5, 10      # feature test: per donor, per donor, across donors
GRAPH_NEIGHBOURS, GRAPH_RESOLUTION = 15, 1.           # display graph
# Owner, 2026-12-07: an Islet or Cluster holds at least two QC-passing endocrine intra cells, so no object on the axis
# has one endocrine cell; the one-cell class of the December 4 fit is dropped rather than left empty.
SIZE_CLASSES = (('2', 2, 2), ('3-5', 3, 5), ('6-10', 6, 10), ('11-30', 11, 30), ('31-100', 31, 100),
                ('>100', 101, np.inf))
VARIANTS = {
    '150 neighbours': dict(neighbours=150),
    '300 neighbours': dict(neighbours=300),
    'exact matching up to 2 endocrine cells': dict(exact_max=2),
    'exact matching up to 5 endocrine cells': dict(exact_max=5),
    'no exact matching': dict(exact_max=0),
    'size is the cell count only': dict(plane='count'),
    'z-score in place of the percentile': dict(zscore=True),
    'immune fractions of typed cells': dict(immune='typed'),
    'immune cells in peri only': dict(immune='peri'),
}
# Limits for later builds. They were set after seeing the first fit's values and guard rebuilds only.
LIMITS = {
    'leave_one_donor_out_min_spearman': ('>=', .98),
    'leave_one_donor_out_max_object_change': ('<=', .20),
    'leave_one_donor_out_max_p95_change': ('<=', .08),
    'leave_one_input_out_min_spearman': ('>=', .90),
    'largest_input_share': ('<=', .25),
    'reference_donor_size_spearman_abs_mean': ('<=', .10),
    'no_effect_rejection_rate': ('<=', .08),
    'no_effect_status_median_min': ('>=', .47),
    'no_effect_status_median_max': ('<=', .53),
    'no_effect_size_class_min': ('>=', .45),
    'no_effect_size_class_max': ('<=', .55),
    'variant_min_spearman': ('>=', .95),
    'tail_min_donors': ('>=', 5),
    'tail_max_donor_share': ('<=', .50),
}


@dataclass(frozen=True)
class Cohort:
    """The fitted objects, sorted by UUID, with the counts the score reads."""
    table: pd.DataFrame
    uuid: np.ndarray
    donor: np.ndarray            # per object, as text
    donors: tuple                # sorted
    donor_index: np.ndarray
    donor_status: np.ndarray     # per donor
    n_endocrine: np.ndarray
    n_cells: np.ndarray          # intra + peri
    area: np.ndarray
    endocrine: np.ndarray        # n x 4 intra counts
    immune: np.ndarray           # n x 5 intra + peri counts

    @property
    def status(self):
        return self.donor_status[self.donor_index]

    def __len__(self):
        return len(self.uuid)


def load_cohort(features):
    """Islets and Clusters with a measured intra-peri pair and at least one typed intra beta cell."""
    keep = features.eligible_pair_current.astype(bool) & features['n_core_Beta cell'].gt(0)
    t = features.loc[keep].sort_values('qupath_object_id').reset_index(drop=True)
    if t.qupath_object_id.duplicated().any():
        raise ValueError('Object UUIDs are not unique.')
    donor = t.case_id.astype(str).to_numpy()
    donors = tuple(sorted(set(donor)))
    index = np.array([donors.index(d) for d in donor])
    per_donor = t.assign(d=donor).groupby('d').donor_status.agg(['first', 'nunique']).loc[list(donors)]
    if (per_donor['nunique'] != 1).any() or not set(per_donor['first']) <= set(STATUSES):
        raise ValueError('A donor has no single known disease state.')
    endocrine = t[[f'n_core_{x}' for x in ENDOCRINE]].to_numpy(float)
    immune = sum(t[[f'n_{r}_{x}' for x in IMMUNE]].to_numpy(float) for r in ('core', 'peri'))
    n_endocrine = t.n_endocrine_core.to_numpy(float)
    n_cells = (t.total_cells_core + t.total_cells_peri).to_numpy(float)
    area = t.core_area_um2.to_numpy(float)
    if not np.array_equal(endocrine.sum(1), n_endocrine):
        raise ValueError('The typed intra endocrine count differs from the sum of its four classes.')
    if (n_endocrine < 1).any() or (t.total_cells_peri < 1).any() or not (np.isfinite(area) & (area > 0)).all():
        raise ValueError('A fitted object lacks an endocrine cell, a peri cell or a positive area.')
    return Cohort(t, t.qupath_object_id.to_numpy(), donor, donors, index, per_donor['first'].to_numpy(),
                  n_endocrine, n_cells, area, endocrine, immune)


def _order(size, area, valid):
    """Every object's neighbours in the standardized (log size, log area) plane, nearest first, ties by UUID order."""
    cols = [np.log(np.where(valid, size, 1.))] + ([] if area is None else [np.log(area)])
    s = np.column_stack(cols)
    s = (s - s[valid].mean(0)) / s[valid].std(0)
    d = ((s[:, None, :] - s[None, :, :]) ** 2).sum(2)
    d[:, ~valid] = np.inf
    return np.argsort(d, axis=1, kind='stable').astype(np.int32)


def _sets(order, other, candidate, weight, neighbours, exact=None):
    """Comparison sets: for each object, its first `neighbours` candidates from other donors, with their weights."""
    ok = candidate[order] & other
    mask = ok & (np.cumsum(ok, axis=1, dtype=np.int32) <= neighbours)
    if exact is not None:
        size, limit = exact
        same = ok & (size[order] == size[:, None])
        use = (size <= limit) & (same.sum(1) >= EXACT_MIN)
        mask[use] = same[use]
    slot = np.cumsum(mask, axis=1, dtype=np.int32) - 1
    rows, cols = np.nonzero(mask)
    members = np.zeros((len(order), int(mask.sum(1).max())), dtype=np.int32)
    weights = np.zeros(members.shape)
    picked = order[rows, cols]
    members[rows, slot[rows, cols]] = picked
    weights[rows, slot[rows, cols]] = weight[picked]
    return members, weights, weights.sum(1)


def _normal_score(reference, own, sets, zscore=False):
    """Donor-weighted mid-rank percentile of `own` among the comparison set's `reference` values, as a normal score."""
    members, weights, total = sets
    y = reference[members]
    with np.errstate(invalid='ignore', divide='ignore'):
        if zscore:
            mean = (weights * y).sum(1) / total
            sd = np.sqrt((weights * (y - mean[:, None]) ** 2).sum(1) / total)
            return np.clip(np.where(sd > 0, (own - mean) / np.where(sd > 0, sd, 1.), 0.), -Z_CLIP, Z_CLIP)
        below = (weights * (y < own[:, None])).sum(1)
        tied = (weights * (y == own[:, None])).sum(1)
        return np.clip(ndtri(np.clip((below + .5 * tied) / total, P_CLIP, 1 - P_CLIP)), -Z_CLIP, Z_CLIP)


@dataclass
class Scores:
    z: np.ndarray            # n x inputs, size-matched normal scores
    centre: np.ndarray       # reference mean of each normal score
    scale: np.ndarray        # donor-weighted SD of each half's signed sum
    halves: np.ndarray       # n x 2
    score: np.ndarray
    columns: tuple           # the inputs kept


class Fit:
    """Reference, weights and comparison sets for one set of objects, labels and settings."""

    def __init__(self, cohort, keep=None, donor_status=None, neighbours=NEIGHBOURS, exact_max=EXACT_MAX,
                 plane='count_area', zscore=False, immune='all', cache=None):
        c = self.c = cohort
        n = len(c)
        self.keep = np.ones(n, bool) if keep is None else np.asarray(keep, bool)
        self.status = (c.donor_status if donor_status is None else np.asarray(donor_status))[c.donor_index]
        self.zscore = zscore
        self.reference = self.keep & (self.status == REFERENCE)
        if not self.reference.any():
            raise ValueError('No reference object.')
        self.w_reference = self._donor_weights(self.reference)
        self.w = self._donor_weights(self.keep)
        if immune == 'all':
            self.immune, self.n_immune = c.immune, c.n_cells
        elif immune == 'typed':
            untyped = sum(c.table[f'n_{r}_{x}'].to_numpy(float) for r in ('core', 'peri') for x in UNTYPED)
            self.immune, self.n_immune = c.immune, c.n_cells - untyped
        elif immune == 'peri':
            self.immune = c.table[[f'n_peri_{x}' for x in IMMUNE]].to_numpy(float)
            self.n_immune = c.table.total_cells_peri.to_numpy(float)
        else:
            raise ValueError(immune)
        if (self.n_immune < 1).any():
            raise ValueError('An immune denominator is empty.')
        area = c.area if plane == 'count_area' else None
        self.cache = cache if cache is not None else {
            'order': (_order(c.n_endocrine, area, self.keep), _order(self.n_immune, area, self.keep)),
            'other': c.donor_index[None, :] != c.donor_index[:, None]}
        order_e, order_i = self.cache['order']
        if 'other_e' not in self.cache:
            other = self.cache['other']
            self.cache['other_e'] = np.take_along_axis(other, order_e.astype(np.intp), axis=1)
            self.cache['other_i'] = np.take_along_axis(other, order_i.astype(np.intp), axis=1)
        self.sets = (
            _sets(order_e, self.cache['other_e'], self.reference, self.w_reference, neighbours,
                  exact=(c.n_endocrine, exact_max) if exact_max else None),
            _sets(order_i, self.cache['other_i'], self.reference, self.w_reference, neighbours))
        if (self.sets[0][2][self.keep] <= 0).any() or (self.sets[1][2][self.keep] <= 0).any():
            raise ValueError('An object has no reference object to be compared with.')

    def _donor_weights(self, mask):
        count = np.bincount(self.c.donor_index[mask], minlength=len(self.c.donors)).astype(float)
        w = np.where(mask, 1. / np.maximum(count[self.c.donor_index], 1.), 0.)
        return w / w.sum()

    def input_scores(self, endocrine=None, immune=None, own=None):
        """Normal scores of the nine inputs. `own` = (endocrine, n_endocrine, immune, n_immune) scores each object's
        own changed counts against the unchanged reference values."""
        c = self.c
        endocrine = c.endocrine if endocrine is None else endocrine
        immune = self.immune if immune is None else immune
        ref = [endocrine[:, j] / c.n_endocrine for j in range(len(ENDOCRINE))] + \
              [immune[:, j] / self.n_immune for j in range(len(IMMUNE))]
        if own is None:
            mine = ref
        else:
            e, ne, i, ni = own
            mine = [e[:, j] / ne for j in range(len(ENDOCRINE))] + [i[:, j] / ni for j in range(len(IMMUNE))]
        return np.column_stack([_normal_score(ref[j], mine[j], self.sets[j >= len(ENDOCRINE)], self.zscore)
                                for j in range(len(INPUTS))])

    def combine(self, z, drop=None, centre=None, scale=None):
        """Centre on the reference mean, sum each half with its signs, scale each half, average the halves."""
        columns = tuple(j for j in range(len(INPUTS)) if j != drop)
        fixed = centre is not None
        centre = (self.w_reference[:, None] * z).sum(0) if centre is None else centre
        signed = (z - centre) * SIGNS
        halves, scales = [], []
        for h in range(2):
            cols = [j for j in columns if (j >= len(ENDOCRINE)) == bool(h)]
            g = signed[:, cols].sum(1)
            s = scale[h] if fixed else np.sqrt((self.w * (g - (self.w * g).sum()) ** 2).sum())
            if not s > 0:
                raise ValueError('A half of the score does not vary.')
            halves.append(g / s)
            scales.append(s)
        halves = np.column_stack(halves)
        return Scores(z, centre, np.array(scales), halves, np.round(halves.mean(1), DECIMALS), columns)

    def scores(self, endocrine=None, immune=None, drop=None):
        return self.combine(self.input_scores(endocrine, immune), drop=drop)

    def percentile(self, score):
        """Donor-weighted percentile among the fitted objects; tied scores share the middle of their weight."""
        idx = np.flatnonzero(self.keep)
        v, w = score[idx], self.w[idx]
        o = np.argsort(v, kind='stable')
        vs = v[o]
        cum = np.r_[0., np.cumsum(w[o])]
        lo, hi = np.searchsorted(vs, v, 'left'), np.searchsorted(vs, v, 'right')
        out = np.full(len(score), np.nan)
        out[idx] = cum[lo] + .5 * (cum[hi] - cum[lo])
        return out

    def donor_medians(self, values):
        c = self.c
        return np.array([np.median(values[self.keep & (c.donor_index == k)]) if (self.keep & (c.donor_index == k)).any()
                         else np.nan for k in range(len(c.donors))])


def spearman(a, b):
    return float(stats.spearmanr(a, b).statistic)


def ranked(medians):
    """Donor medians at the precision of the registered score, for the rank statistics between donors. Values equal
    in exact arithmetic then rank as ties: rounding error of one unit in the last place otherwise splits the tie and
    moves the statistic (2026-12-07: two donors' endocrine-half medians, equal in exact arithmetic, differed by
    5.6e-17 and moved the Kruskal-Wallis H from 4.0025 to 3.8823)."""
    return np.round(np.asarray(medians, dtype=float), DECIMALS)


def kruskal(medians, labels):
    medians = ranked(medians)
    groups = [medians[(labels == s) & np.isfinite(medians)] for s in STATUSES]
    return float(stats.kruskal(*groups).statistic)


def status_order(labels):
    return np.array([STATUSES.index(s) for s in labels])


# ---------------------------------------------------------------------------------------------- per-object flags

def one_cell_shift(fit, result, pseudotime):
    """Change in an object's pseudotime when one of its cells is added, removed or called another input class, with
    its comparison sets, the centre, the scales and every other object unchanged. Returns the largest absolute change
    per object and the median signed change for each kind of change."""
    c = fit.c
    n = len(c)
    idx = np.flatnonzero(fit.keep)
    order = np.argsort(result.score[idx], kind='stable')
    sorted_scores = result.score[idx][order]
    cum = np.r_[0., np.cumsum(fit.w[idx][order])]

    def moved(endocrine, immune, n_immune, valid):
        z = fit.input_scores(own=(endocrine, c.n_endocrine, immune, n_immune))
        new = fit.combine(z, centre=result.centre, scale=result.scale).score
        lo, hi = np.searchsorted(sorted_scores, new, 'left'), np.searchsorted(sorted_scores, new, 'right')
        below = cum[lo] - fit.w * (result.score < new)
        tied = (cum[hi] - cum[lo]) - fit.w * (result.score == new)
        return np.where(valid & fit.keep, below + .5 * tied + .5 * fit.w - pseudotime, np.nan)

    def median(shift, mask=None):
        v = shift[np.isfinite(shift) if mask is None else np.isfinite(shift) & mask]
        return dict(n_objects=int(len(v)), median_change=float(np.median(v)) if len(v) else None,
                    percent_moving_over_0_10=float(100 * np.mean(np.abs(v) > .10)) if len(v) else None)

    largest = np.zeros(n)
    summary = {}
    for j, name in enumerate(IMMUNE):
        for step, word in ((1., 'added'), (-1., 'removed')):
            valid = (fit.immune[:, j] + step >= 0) & (fit.n_immune + step >= 1)
            immune = fit.immune.copy()
            immune[:, j] = np.maximum(immune[:, j] + step, 0)
            shift = moved(c.endocrine, immune, np.maximum(fit.n_immune + step, 1), valid)
            largest = np.fmax(largest, np.abs(shift))
            summary[f'one {name} {word}'] = median(shift)
    beta = ENDOCRINE.index('Beta cell')
    classes = (('2', 2, 2), ('3-5', 3, 5), ('6-10', 6, 10), ('11-30', 11, 30), ('>30', 31, np.inf))
    for j, name in enumerate(ENDOCRINE):
        if j == beta:
            continue
        for src, dst, label in ((beta, j, f'one Beta cell called {name}'), (j, beta, f'one {name} called Beta cell')):
            valid = c.endocrine[:, src] >= (2 if src == beta else 1)       # an object keeps at least one beta cell
            endocrine = c.endocrine.copy()
            endocrine[valid, src] -= 1
            endocrine[valid, dst] += 1
            shift = moved(endocrine, fit.immune, fit.n_immune, valid)
            largest = np.fmax(largest, np.abs(shift))
            summary[label] = median(shift) | {'by_endocrine_count': {
                k: median(shift, (c.n_endocrine >= lo) & (c.n_endocrine <= hi)) for k, lo, hi in classes}}
    return largest, summary


def outside_reference_size(fit):
    """Objects whose endocrine or total cell count lies outside the range of the reference objects."""
    c = fit.c
    out = {}
    for name, size in (('endocrine_cells', c.n_endocrine), ('all_cells', fit.n_immune)):
        out[name] = (size < size[fit.reference].min()) | (size > size[fit.reference].max())
    return out


def weighted_correlation(a, b, w):
    da, db = a - (w * a).sum(), b - (w * b).sum()
    return float((w * da * db).sum() / np.sqrt((w * da ** 2).sum() * (w * db ** 2).sum()))


# ---------------------------------------------------------------------------------------------- rebuild guards

def input_shares(fit, result):
    """Each input's share of the donor-weighted variance of the score."""
    parts = (result.z - result.centre) * SIGNS / result.scale[(np.arange(len(INPUTS)) >= len(ENDOCRINE)).astype(int)] / 2
    w = fit.w
    total = parts.sum(1)
    dev = total - (w * total).sum()
    return np.array([(w * (parts[:, j] - (w * parts[:, j]).sum()) * dev).sum() for j in range(len(INPUTS))]) / \
        (w * dev ** 2).sum()


def leave_one_input_out(fit, result):
    return {INPUTS[j]: spearman(fit.combine(result.z, drop=j).score, result.score) for j in range(len(INPUTS))}


def leave_one_donor_out(cohort, result, settings):
    rows = []
    for k, donor in enumerate(cohort.donors):
        keep = cohort.donor_index != k
        refit = Fit(cohort, keep=keep, **settings)
        score = refit.scores().score
        change = np.abs(refit.percentile(score) - refit.percentile(result.score))[keep]
        rows.append(dict(omitted_donor=donor, donor_status=cohort.donor_status[k], n_remaining=int(keep.sum()),
                         spearman=spearman(score[keep], result.score[keep]), max_object_change=float(change.max()),
                         p95_object_change=float(np.percentile(change, 95)),
                         objects_moved_over_0_05=int((change > .05).sum()),
                         objects_moved_over_0_10=int((change > .10).sum())))
    return pd.DataFrame(rows)


def reference_size_association(fit, result):
    """Spearman of the score with the endocrine count inside each donor (with at least ten objects)."""
    c = fit.c
    rows = []
    for k, donor in enumerate(c.donors):
        m = c.donor_index == k
        if m.sum() >= 10:
            rows.append(dict(case_id=donor, donor_status=c.donor_status[k], n_objects=int(m.sum()),
                             spearman_endocrine_count=spearman(result.score[m], c.n_endocrine[m]),
                             spearman_total_cells=spearman(result.score[m], c.n_cells[m]),
                             spearman_area=spearman(result.score[m], c.area[m])))
    return pd.DataFrame(rows)


def tails(fit, pseudotime):
    c = fit.c
    out = {}
    for name, m in (('highest_5_percent', pseudotime >= .95), ('lowest_5_percent', pseudotime <= .05)):
        share = np.bincount(c.donor_index[m], weights=fit.w[m], minlength=len(c.donors))
        out[name] = dict(n_objects=int(m.sum()), n_donors=int((share > 0).sum()),
                         largest_donor_share=float(share.max() / share.sum()) if m.any() else None)
    return out


def variants(cohort, result):
    out = {}
    for name, change in VARIANTS.items():
        fit = Fit(cohort, **change)
        other = fit.scores()
        medians = fit.donor_medians(fit.percentile(other.score))
        out[name] = dict(spearman=spearman(other.score, result.score),
                         kruskal_wallis_h=kruskal(medians, cohort.donor_status))
    return out


# ---------------------------------------------------------------------------------------------- random draws

_SHARED = {}


def _relabel_chunk(task):
    seed, count = task
    cohort, cache, settings = _SHARED['cohort'], _SHARED['cache'], _SHARED['settings']
    rng = np.random.default_rng(seed)
    out = np.empty((count, 4))
    for b in range(count):
        labels = rng.permutation(cohort.donor_status)
        fit = Fit(cohort, donor_status=labels, cache=cache, **settings)
        r = fit.scores()
        medians = fit.donor_medians(fit.percentile(r.score))
        out[b] = (kruskal(medians, labels), spearman(status_order(labels), ranked(medians)),
                  kruskal(fit.donor_medians(r.halves[:, 0]), labels), kruskal(fit.donor_medians(r.halves[:, 1]), labels))
    return out


def _simulate(rng, cohort, fit, p_endocrine, p_immune):
    n = len(cohort)
    endocrine = np.empty_like(cohort.endocrine)
    todo = np.ones(n, bool)
    while todo.any():                                   # every simulated object keeps at least one beta cell
        idx = np.flatnonzero(todo)
        endocrine[idx] = rng.multinomial(cohort.n_endocrine[idx].astype(int), p_endocrine)
        todo[idx] = endocrine[idx, ENDOCRINE.index('Beta cell')] < 1
    immune = rng.multinomial(fit.n_immune.astype(int), np.r_[p_immune, 1 - p_immune.sum()])[:, :len(IMMUNE)]
    return endocrine, immune.astype(float)


def _simulation_chunk(task):
    seed, count = task
    cohort, fit = _SHARED['cohort'], _SHARED['fit']
    rng = np.random.default_rng(seed)
    p_e = cohort.endocrine.sum(0) / cohort.n_endocrine.sum()
    p_i = fit.immune.sum(0) / fit.n_immune.sum()
    classes = [(cohort.n_endocrine >= lo) & (cohort.n_endocrine <= hi) for _, lo, hi in SIZE_CLASSES]
    reference_donors = np.flatnonzero(cohort.donor_status == REFERENCE)
    rows = []
    for _ in range(count):
        r = fit.scores(*_simulate(rng, cohort, fit, p_e, p_i))
        pseudotime = fit.percentile(r.score)
        medians = fit.donor_medians(pseudotime)
        size = [float((fit.w[m] * pseudotime[m]).sum() / fit.w[m].sum()) for m in classes]
        inside = [spearman(r.score[cohort.donor_index == k], cohort.n_endocrine[cohort.donor_index == k])
                  for k in reference_donors]
        rows.append([kruskal(medians, cohort.donor_status), spearman(status_order(cohort.donor_status), ranked(medians)),
                     float(np.mean(inside)), *medians, *size])
    return np.array(rows)


def _run(worker, draws, workers, salt):
    seeds = np.random.SeedSequence([SEED, salt]).spawn(CHUNKS)
    counts = [draws // CHUNKS + (k < draws % CHUNKS) for k in range(CHUNKS)]
    tasks = [(s, n) for s, n in zip(seeds, counts) if n]
    if workers <= 1:
        parts = [worker(t) for t in tasks]
    else:
        with get_context('fork').Pool(workers) as pool:
            parts = pool.map(worker, tasks)
    return np.vstack(parts)


def relabelling_test(cohort, fit, result, settings, draws, workers):
    """Reassign the donors' disease labels at random; re-choose the reference and refit everything each time."""
    _SHARED.update(cohort=cohort, cache=fit.cache, settings=settings)
    null = _run(_relabel_chunk, draws, workers, 1)
    medians = fit.donor_medians(fit.percentile(result.score))
    observed = np.array([kruskal(medians, cohort.donor_status), spearman(status_order(cohort.donor_status), ranked(medians)),
                         kruskal(fit.donor_medians(result.halves[:, 0]), cohort.donor_status),
                         kruskal(fit.donor_medians(result.halves[:, 1]), cohort.donor_status)])
    reached = (null >= observed - 1e-12).sum(0)
    names = ('kruskal_wallis_h', 'status_order_spearman', 'kruskal_wallis_h_endocrine_half',
             'kruskal_wallis_h_immune_half')
    return {name: dict(observed=float(observed[k]), draws_reaching_observed=int(reached[k]),
                       p_value=float((reached[k] + 1) / (len(null) + 1)), null_mean=float(null[:, k].mean()))
            for k, name in enumerate(names)} | {
        'draws': int(len(null)), 'asymptotic_rejection_rate_under_relabelling': float((null[:, 0] > 5.991464547107979).mean())}


def no_effect_simulation(cohort, fit, result, draws, workers):
    """Objects keep their sizes; cells are drawn from the pooled proportions, so no donor or disease effect exists."""
    _SHARED.update(cohort=cohort, fit=fit)
    sim = _run(_simulation_chunk, draws, workers, 2)
    nd = len(cohort.donors)
    medians, size = sim[:, 3:3 + nd].mean(0), sim[:, 3 + nd:].mean(0)
    observed = kruskal(fit.donor_medians(fit.percentile(result.score)), cohort.donor_status)
    return dict(draws=int(len(sim)), rejection_rate=float((sim[:, 0] > 5.991464547107979).mean()),
                share_reaching_observed_h=float((sim[:, 0] >= observed - 1e-12).mean()),
                status_order_spearman_mean=float(sim[:, 1].mean()),
                reference_donor_size_spearman_mean=float(sim[:, 2].mean()),
                mean_donor_median_by_status={s: float(medians[cohort.donor_status == s].mean()) for s in STATUSES},
                mean_donor_median_range=[float(medians.min()), float(medians.max())],
                mean_pseudotime_by_endocrine_count={name: float(v) for (name, _, _), v in zip(SIZE_CLASSES, size)})


# ---------------------------------------------------------------------------------------------- disease states

def holm(p):
    p = np.asarray(p, float)
    o = np.argsort(p)
    adjusted = np.maximum.accumulate((len(p) - np.arange(len(p))) * p[o]).clip(max=1.)
    out = np.empty(len(p))
    out[o] = adjusted
    return out


def disease_states(cohort, fit, result, pseudotime):
    medians = fit.donor_medians(pseudotime)
    labels = cohort.donor_status
    pairs = [(a, b) for i, a in enumerate(STATUSES) for b in STATUSES[i + 1:]]
    tied = ranked(medians)
    raw = [float(stats.mannwhitneyu(tied[labels == a], tied[labels == b], alternative='two-sided',
                                    method='exact').pvalue) for a, b in pairs]
    return dict(
        donor_median_by_status={s: dict(median=float(np.median(medians[labels == s])),
                                        minimum=float(medians[labels == s].min()),
                                        maximum=float(medians[labels == s].max()), n_donors=int((labels == s).sum()))
                                for s in STATUSES},
        kruskal_wallis_h=kruskal(medians, labels),
        kruskal_wallis_asymptotic_p=float(stats.kruskal(*[tied[labels == s] for s in STATUSES]).pvalue),
        pairwise_exact_mann_whitney=[dict(group_a=a, group_b=b, p_value=p, p_holm=float(q))
                                     for (a, b), p, q in zip(pairs, raw, holm(raw))],
        percent_objects_below_half={s: float(100 * np.mean(pseudotime[cohort.status == s] < .5)) for s in STATUSES},
        note='Reported, not used to choose or gate anything. The design was chosen with the group medians visible.')


def donor_table(cohort, fit, result, pseudotime, features):
    eligible = features.loc[features.eligible_pair_current.astype(bool)].assign(d=lambda t: t.case_id.astype(str))
    n_eligible = eligible.groupby('d').size()
    rows = []
    for k, donor in enumerate(cohort.donors):
        m = cohort.donor_index == k
        p = pseudotime[m]
        rows.append(dict(case_id=int(cohort.table.case_id[m].iloc[0]), donor_status=cohort.donor_status[k],
                         n_objects=int(m.sum()), n_eligible_objects=int(n_eligible[donor]),
                         retained_share=float(m.sum() / n_eligible[donor]), median_pseudotime=float(np.median(p)),
                         q25_pseudotime=float(np.quantile(p, .25)), q75_pseudotime=float(np.quantile(p, .75)),
                         median_score=float(np.median(result.score[m])),
                         median_score_endocrine=float(np.median(result.halves[m, 0])),
                         median_score_immune=float(np.median(result.halves[m, 1]))))
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------------------------- feature tests

def _partial_r(y, target, covariates):
    x = np.column_stack([np.ones(len(y)), covariates])
    ry = y - x @ np.linalg.lstsq(x, y, rcond=None)[0]
    rt = target - x @ np.linalg.lstsq(x, target, rcond=None)[0]
    if ry.std() < 1e-12 or rt.std() < 1e-12:
        return np.nan
    return float(np.corrcoef(ry, rt)[0, 1])


def _across_donors(cohort, value, present, target, defined):
    """Within-donor partial correlation of `value` with `target`, holding log cell count and log area."""
    covariates = np.column_stack([np.log(cohort.n_cells), np.log(cohort.area)])
    r, t1d = [], 0
    for k in range(len(cohort.donors)):
        m = (cohort.donor_index == k) & defined
        if m.sum() < MIN_OBJECTS or (present & m).sum() < MIN_PRESENT:
            continue
        one = _partial_r(value[m], target[m], covariates[m])
        if np.isfinite(one):
            r.append(one)
            t1d += cohort.donor_status[k] == 'T1D'
    r = np.array(r)
    row = dict(n_donors=len(r), n_t1d_donors=int(t1d), estimable=len(r) >= MIN_DONORS, median_partial_r=None,
               n_donors_same_sign=None, p_value=None)
    if row['estimable']:
        med = float(np.median(r))
        row.update(median_partial_r=med, n_donors_same_sign=int((np.sign(r) == np.sign(med)).sum()),
                   p_value=float(stats.wilcoxon(r).pvalue) if np.any(r != 0) else 1.)
    return row


def feature_normal_score(fit, count, denominator):
    """A class fraction ranked against reference objects of the same denominator and area, as for the inputs."""
    c = fit.c
    defined = denominator > 0
    order = _order(np.where(defined, denominator, 1.), c.area, defined & fit.keep)
    other = np.take_along_axis(c.donor_index[None, :] != c.donor_index[:, None], order.astype(np.intp), axis=1)
    sets = _sets(order, other, fit.reference & defined, fit.w_reference, NEIGHBOURS)
    value = np.where(defined, count / np.where(defined, denominator, 1.), 0.)
    return _normal_score(value, value, sets), defined & (sets[2] > 0)


def feature_tests(cohort, fit, result):
    """Which features may be tested against the score, and the within-donor test of each."""
    t = cohort.table
    rows = []
    for region, parts in REGIONS.items():
        cells = sum(t[f'total_cells_{r}'].to_numpy(float) for r in parts)
        immune = sum(t[f'n_{r}_{x}'].to_numpy(float) for r in parts for x in IMMUNE)
        for label in APPLICABLE:
            count = sum(t[f'n_{r}_{label}'].to_numpy(float) for r in parts)
            value, defined = feature_normal_score(fit, count, cells - immune)
            rows.append(dict(feature=f'{label} [{region}]', source_class=label, region=region, role='applicable',
                             target='score', denominator=f'{region} cells outside the five immune input classes',
                             percent_objects_present=float(100 * np.mean(count[defined] > 0)),
                             **_across_donors(cohort, value, count > 0, result.score, defined)))
    for j, label in enumerate(INPUTS):
        half = int(j >= len(ENDOCRINE))
        count = (cohort.endocrine if not half else fit.immune)[:, j - half * len(ENDOCRINE)]
        rows.append(dict(feature=f'{label} [input]', source_class=label,
                         region='intra+peri' if half else 'intra', role='input',
                         target=f'score_{HALVES[1 - half]}',
                         denominator='all intra + peri cells' if half else 'typed intra endocrine cells',
                         percent_objects_present=float(100 * np.mean(count > 0)),
                         **_across_donors(cohort, result.z[:, j], count > 0, result.halves[:, 1 - half],
                                          np.ones(len(cohort), bool))))
    out = pd.DataFrame(rows)
    out['q_value'] = np.nan
    ok = out.estimable.to_numpy()
    if ok.any():
        p = out.loc[ok, 'p_value'].to_numpy(float)
        o = np.argsort(p)
        q = np.minimum.accumulate((p[o] * len(p) / (np.arange(len(p)) + 1))[::-1])[::-1].clip(max=1.)
        back = np.empty(len(p))
        back[o] = q
        out.loc[ok, 'q_value'] = back
    out['reason_not_estimable'] = np.where(ok, '', f'fewer than {MIN_DONORS} donors with at least {MIN_OBJECTS} objects '
                                                    f'and {MIN_PRESENT} objects where the class is present')
    return out


# ---------------------------------------------------------------------------------------------- display graph

def display_graph(halves):
    """Leiden clusters and a PAGA-initialised ForceAtlas2 layout of the two half-scores, fitted on one thread."""
    import anndata as ad
    import numba
    import scanpy as sc
    from threadpoolctl import threadpool_limits

    before = numba.get_num_threads()
    numba.set_num_threads(1)
    try:
        with threadpool_limits(1):
            a = ad.AnnData(np.ascontiguousarray(halves, dtype=np.float64))
            sc.pp.neighbors(a, n_neighbors=GRAPH_NEIGHBOURS, use_rep='X', metric='euclidean', random_state=0)
            sc.tl.leiden(a, resolution=GRAPH_RESOLUTION, key_added='leiden', flavor='igraph', n_iterations=2,
                         directed=False, random_state=0)
            sc.tl.paga(a, groups='leiden')
            sc.pl.paga(a, plot=False)                   # PAGA positions seed the layout
            sc.tl.draw_graph(a, init_pos='paga', random_state=0)
    finally:
        numba.set_num_threads(before)
    key = next(k for k in a.obsm if k.startswith('X_draw_graph'))
    xy = np.asarray(a.obsm[key], dtype=float)
    cluster = a.obs['leiden'].astype(str).to_numpy()
    names = [str(c) for c in a.obs['leiden'].cat.categories]
    links = a.uns['paga']['connectivities'].tocoo()
    edges = [dict(from_cluster=names[i], to_cluster=names[j], connectivity=float(v))
             for i, j, v in zip(links.row, links.col, links.data) if i < j]
    # How much of the neighbourhood and of the score the picture keeps.
    from sklearn.neighbors import NearestNeighbors
    k = GRAPH_NEIGHBOURS
    near = NearestNeighbors(n_neighbors=k + 1).fit(halves).kneighbors(halves, return_distance=False)[:, 1:]
    shown = NearestNeighbors(n_neighbors=k + 1).fit(xy).kneighbors(xy, return_distance=False)[:, 1:]
    kept = float(np.mean([len(set(a_) & set(b_)) / k for a_, b_ in zip(near, shown)]))
    design = np.column_stack([np.ones(len(xy)), xy])
    score = halves.mean(1)
    residual = score - design @ np.linalg.lstsq(design, score, rcond=None)[0]
    info = dict(neighbours=k, metric='euclidean', leiden_resolution=GRAPH_RESOLUTION, layout_key=key,
                n_clusters=len(names), cluster_links=edges, share_of_neighbours_kept_on_screen=kept,
                r_squared_score_on_layout=float(1 - residual.var() / score.var()),
                software={name: version(name) for name in ('scanpy', 'anndata', 'igraph', 'leidenalg', 'fa2-modified')},
                note='A picture of the two half-scores. It does not order the objects and is not evidence for the score.')
    return xy, cluster, info


# ---------------------------------------------------------------------------------------------- the whole build

def evaluate(values):
    out = {}
    for name, (rule, limit) in LIMITS.items():
        value = values[name]
        out[name] = dict(value=value, rule=f'{rule} {limit}',
                         passed=bool(value >= limit if rule == '>=' else value <= limit))
    return out


def build(features, draws=20000, simulations=1000, workers=1, graph=False, log=print):
    cohort = load_cohort(features)
    settings = dict(neighbours=NEIGHBOURS, exact_max=EXACT_MAX)
    fit = Fit(cohort, **settings)
    result = fit.scores()
    pseudotime = fit.percentile(result.score)
    log(f'fitted {len(cohort)} objects from {len(cohort.donors)} donors; {int(fit.reference.sum())} reference objects')

    shares = input_shares(fit, result)
    lofo = leave_one_input_out(fit, result)
    lodo = leave_one_donor_out(cohort, result, settings)
    log('leave-one-out refits done')
    size = reference_size_association(fit, result)
    ends = tails(fit, pseudotime)
    alt = variants(cohort, result)
    log('setting variants done')
    simulation = no_effect_simulation(cohort, fit, result, simulations, workers)
    log('no-effect simulation done')
    relabel = relabelling_test(cohort, fit, result, settings, draws, workers)
    log('relabelling test done')
    tests = feature_tests(cohort, fit, result)

    reference_size = size.loc[size.donor_status == REFERENCE, 'spearman_endocrine_count']
    size_classes = simulation['mean_pseudotime_by_endocrine_count'].values()
    by_status = simulation['mean_donor_median_by_status'].values()
    guards = evaluate({
        'leave_one_donor_out_min_spearman': float(lodo.spearman.min()),
        'leave_one_donor_out_max_object_change': float(lodo.max_object_change.max()),
        'leave_one_donor_out_max_p95_change': float(lodo.p95_object_change.max()),
        'leave_one_input_out_min_spearman': float(min(lofo.values())),
        'largest_input_share': float(shares.max()),
        'reference_donor_size_spearman_abs_mean': float(abs(reference_size.mean())),
        'no_effect_rejection_rate': simulation['rejection_rate'],
        'no_effect_status_median_min': float(min(by_status)), 'no_effect_status_median_max': float(max(by_status)),
        'no_effect_size_class_min': float(min(size_classes)), 'no_effect_size_class_max': float(max(size_classes)),
        'variant_min_spearman': float(min(v['spearman'] for v in alt.values())),
        'tail_min_donors': min(e['n_donors'] for e in ends.values()),
        'tail_max_donor_share': float(max(e['largest_donor_share'] for e in ends.values())),
    })

    shift, shift_summary = one_cell_shift(fit, result, pseudotime)
    outside = outside_reference_size(fit)
    objects = pd.DataFrame({
        'object_uuid': cohort.uuid, 'case_id': cohort.table.case_id.to_numpy(), 'donor_status': cohort.status,
        'object_class': cohort.table.object_class.to_numpy(), 'n_endocrine': cohort.n_endocrine.astype(int),
        'n_cells': cohort.n_cells.astype(int), 'area_um2': cohort.area, 'donor_weight': fit.w,
        **{f'z_{key}': result.z[:, j] for j, key in enumerate(INPUT_KEYS)},
        'score_endocrine': result.halves[:, 0], 'score_immune': result.halves[:, 1], 'score': result.score,
        'pseudotime': pseudotime, 'one_cell_shift': shift,
        'few_endocrine_cells': cohort.n_endocrine <= 2,
        'outside_nd_size_range': outside['endocrine_cells'] | outside['all_cells']})
    graph_info = None
    if graph:
        xy, cluster, graph_info = display_graph(result.halves)
        objects['paga_x'], objects['paga_y'], objects['paga_cluster'] = xy[:, 0], xy[:, 1], cluster
        log(f"display graph done: {graph_info['n_clusters']} clusters")
    big = cohort.n_endocrine >= 10
    beta_share = cohort.endocrine[:, 0] / cohort.n_endocrine
    decile = pd.qcut(pseudotime[big], 10, labels=False)
    ready = dict(
        method=METHOD, passed=all(g['passed'] for g in guards.values()), guards=guards,
        settings=dict(neighbours=NEIGHBOURS, exact_endocrine_count_up_to=EXACT_MAX, exact_minimum_reference=EXACT_MIN,
                      percentile_limits=[P_CLIP, 1 - P_CLIP], normal_score_limit=Z_CLIP, score_decimals=DECIMALS,
                      reference_status=REFERENCE, seed=SEED, relabelling_draws=draws, simulations=simulations,
                      inputs=[dict(source_class=n, column=f'z_{INPUT_KEYS[j]}', half=HALVES[j >= len(ENDOCRINE)],
                                   direction=int(SIGNS[j]), reference_mean=float(result.centre[j]))
                              for j, n in enumerate(INPUTS)]),
        n_fitted=len(cohort), n_donors=len(cohort.donors), n_reference_objects=int(fit.reference.sum()),
        n_reference_donors=int((cohort.donor_status == REFERENCE).sum()),
        fitted_by_status={s: int((cohort.status == s).sum()) for s in STATUSES},
        input_share_of_score_variance={n: float(v) for n, v in zip(INPUTS, shares)},
        half_scales=dict(zip(HALVES, map(float, result.scale))),
        spearman_between_halves=spearman(result.halves[:, 0], result.halves[:, 1]),
        donor_weighted_correlation_between_halves=weighted_correlation(result.halves[:, 0], result.halves[:, 1], fit.w),
        leave_one_input_out_spearman=lofo, leave_one_donor_out=lodo.to_dict('records'),
        size_association_within_donor=size.to_dict('records'), tails=ends, setting_variants=alt,
        no_effect_simulation=simulation, relabelling_test=relabel,
        disease_states=disease_states(cohort, fit, result, pseudotime),
        beta_share=dict(spearman_all_objects=spearman(pseudotime, beta_share),
                        spearman_ten_or_more_endocrine_cells=spearman(pseudotime[big], beta_share[big]),
                        median_by_pseudotime_decile_ten_or_more_endocrine_cells=[
                            float(np.median(beta_share[big][decile == k])) for k in range(10)],
                        note='Beta share is an input, so this trend is built in.'),
        flags=dict(few_endocrine_cells=int(objects.few_endocrine_cells.sum()),
                   outside_nd_size_range=int(objects.outside_nd_size_range.sum()),
                   outside_nd_endocrine_count_range=int(outside['endocrine_cells'].sum()),
                   outside_nd_all_cell_range=int(outside['all_cells'].sum()),
                   nd_endocrine_count_range=[int(cohort.n_endocrine[fit.reference].min()),
                                             int(cohort.n_endocrine[fit.reference].max())],
                   nd_all_cell_range=[int(fit.n_immune[fit.reference].min()), int(fit.n_immune[fit.reference].max())],
                   median_one_cell_shift=float(objects.one_cell_shift.median())),
        one_cell_changes=shift_summary,
        display_graph=graph_info,
        feature_roles=dict(applicable=list(APPLICABLE), inputs=list(INPUTS), not_tested=NOT_TESTED,
                           test=f'In each donor with at least {MIN_OBJECTS} objects and {MIN_PRESENT} objects where the '
                                'class is present: partial correlation between the size-matched normal score of the '
                                'class fraction and the score, holding log cell count and log intra area. Across donors '
                                f'(at least {MIN_DONORS}): Wilcoxon signed-rank test; Benjamini-Hochberg q over the '
                                'estimable features. An input is tested against the other half of the score only.'),
        description='Cross-sectional ordering of beta-containing islets and endocrine clusters relative to ND objects '
                    'of the same size. Chronology is unknown.',
        software={name: version(name) for name in ('numpy', 'pandas', 'scipy')} | {'python': sys.version.split()[0]})
    return dict(objects=objects, donors=donor_table(cohort, fit, result, pseudotime, features), features=tests,
                ready=ready, cohort=cohort, fit=fit, result=result)


def _plain(value):
    if isinstance(value, dict):
        return {str(k): _plain(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_plain(v) for v in value]
    if isinstance(value, (np.bool_, bool)):
        return bool(value)
    if isinstance(value, np.integer):
        return int(value)
    if isinstance(value, (np.floating, float)):
        return float(value) if np.isfinite(value) else None
    return value


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    parser.add_argument('--features', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--draws', type=int, default=20000, help='donor relabellings with refit')
    parser.add_argument('--simulations', type=int, default=1000, help='no-effect datasets')
    parser.add_argument('--workers', type=int, default=max(1, min(16, (os.cpu_count() or 2) - 2)))
    parser.add_argument('--graph', action='store_true', help='also fit the display graph (needs scanpy)')
    args = parser.parse_args(argv)
    features = pd.read_csv(args.features, low_memory=False)
    built = build(features, args.draws, args.simulations, args.workers, args.graph)
    args.out.mkdir(parents=True, exist_ok=True)
    built['objects'].to_csv(args.out / 'balanced_object_scores.csv', index=False, float_format='%.17g')
    built['donors'].to_csv(args.out / 'balanced_donors.csv', index=False, float_format='%.17g')
    built['features'].to_csv(args.out / 'balanced_features.csv', index=False, float_format='%.17g')
    ready = built['ready'] | dict(
        features_sha256=sha256(args.features.read_bytes()).hexdigest(),
        producer_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
        files={name: sha256((args.out / name).read_bytes()).hexdigest()
               for name in ('balanced_object_scores.csv', 'balanced_donors.csv', 'balanced_features.csv')})
    pending = args.out / 'balanced_ready.pending'
    pending.write_text(json.dumps(_plain(ready), indent=2, allow_nan=False) + '\n')
    pending.replace(args.out / 'balanced_ready.json')
    failed = [name for name, g in ready['guards'].items() if not g['passed']]
    print('guards passed' if not failed else 'GUARDS OUTSIDE THEIR LIMITS: ' + ', '.join(failed))
    return 1 if failed else 0


if __name__ == '__main__':
    raise SystemExit(main())
