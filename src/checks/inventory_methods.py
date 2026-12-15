# -*- coding: utf-8 -*-
"""Numbers for the comparison of accounting approaches (manuscript Section 4.5, Table 5).

1. Statistical identification of natural-disturbance years as in the example of Box 2.2K of the 2019 Refinement to the 2006 IPCC
   Guidelines (Volume 4, Chapter 2, Section 2.6.3): values larger than the mean plus two standard deviations are removed
   iteratively; the mean of the remaining series is the background level and twice its standard deviation the margin; a year
   is a natural-disturbance year when its emission exceeds background level + margin, and the amount above the background
   level is the disaggregated emission. Applied here to the annual living-biomass loss of the ledger, 2004-2025. The box does
   not say whether the sample or the population standard deviation is meant; both are reported.
2. Removals that the same example would disaggregate on the disturbed land: the immediate emission F spread evenly over a
   recovery period of X years (F / X per year, starting the year after the disturbance), with X = 20 yr as in the box, compared
   with the re-accumulation of the ledger; and the uniform X that reproduces the ledger's re-accumulation to 2025.

Inputs: ledger_annual.csv, ledger_summary.json. Usage (from the working directory): python src/checks/inventory_methods.py v2 checks/inventory_methods.json"""
import json, sys
import numpy as np, pandas as pd

D = sys.argv[1] if len(sys.argv) > 1 else 'v2'
OUTF = sys.argv[2] if len(sys.argv) > 2 else 'inventory_methods.json'
T = pd.read_csv(D + '/ledger_annual.csv'); S = json.load(open(D + '/ledger_summary.json'))
yrs = T.year.values.astype(int); L = T.loss.values.astype(float); G = T.gain.values.astype(float); END = int(yrs.max())
OUT = {'years': [int(yrs.min()), END], 'loss_total': float(L.sum()), 'gain_total': float(G.sum())}


def background(x, ddof):
    """iterative removal of values above mean + 2 SD; returns the mean and SD of the remaining series, the mask and the rounds"""
    keep = np.ones(len(x), bool); rounds = []
    while True:
        m, s = x[keep].mean(), x[keep].std(ddof=ddof); out = keep & (x > m + 2 * s)
        if not out.any(): return m, s, keep, rounds
        rounds.append([int(y) for y in yrs[out]]); keep &= ~out


for ddof, name in ((1, 'sample_sd'), (0, 'population_sd')):
    m, s, keep, rounds = background(L, ddof); thr = m + 2 * s; nd = L > thr; exc = (L[nd] - m)
    OUT[name] = {'background_level': float(m), 'sd': float(s), 'margin': float(2 * s), 'threshold': float(thr),
                 'years_in_background_series': int(keep.sum()), 'removed_by_round': rounds,
                 'natural_disturbance_years': [int(y) for y in yrs[nd]], 'loss_in_those_years': float(L[nd].sum()),
                 'amount_above_background': float(exc.sum()), 'share_of_total_loss': float(exc.sum() / L.sum()),
                 'remaining_component': float(L.sum() - exc.sum()),
                 'by_year': {int(y): {'loss': float(v), 'above_background': float(v - m)} for y, v in zip(yrs[nd], L[nd])}}


def linear_removals(F, X):
    """removals accrued to the end of the series when each year's loss is recovered evenly over X years from the next year on"""
    return float(sum(f * min(1.0, (END - y) / X) for y, f in zip(yrs, F)))


X = 20
OUT['linear_recovery'] = {'X_years': X, 'removals_to_end_all_losses': linear_removals(L, X), 'ledger_reaccumulation': float(G.sum()),
                          'ratio_to_ledger': linear_removals(L, X) / float(G.sum()),
                          'cohort_2009': {'loss': S['cohort_2009']['loss'], 'ledger_gain': S['cohort_2009']['gain'],
                                          'ledger_share': S['cohort_2009']['gain'] / S['cohort_2009']['loss'],
                                          'linear_share_X20': min(1.0, (END - 2009) / X), 'linear_gain_X20': S['cohort_2009']['loss'] * min(1.0, (END - 2009) / X)}}
lo, hi = 1.0, 2000.0
for _ in range(200):                      # bisection: removals decrease as X grows
    mid = 0.5 * (lo + hi)
    if linear_removals(L, mid) > G.sum(): lo = mid
    else: hi = mid
OUT['linear_recovery']['X_matching_ledger'] = float(0.5 * (lo + hi)); OUT['linear_recovery']['check_at_X'] = linear_removals(L, 0.5 * (lo + hi))
OUT['linear_recovery']['X_matching_cohort_2009'] = float((END - 2009) / (S['cohort_2009']['gain'] / S['cohort_2009']['loss']))
OUT['stand_average'] = {'loss_full_stand_stock': S['variants']['unadjusted stand stock (tree cover 2000 >= 30%)']['loss_total'],
                        'loss_2009_full_stand_stock': S['variants']['unadjusted stand stock (tree cover 2000 >= 30%)']['loss_2009'],
                        'ratio_to_central': S['variants']['unadjusted stand stock (tree cover 2000 >= 30%)']['loss_total'] / S['loss_total'],
                        'inventory_disturbance_2004_2024': S['nir_dist_2004_2024'], 'ledger_loss_2004_2024': S['loss_2004_2024']}
json.dump(OUT, open(OUTF, 'w'), indent=1)
print(json.dumps(OUT, indent=1))
