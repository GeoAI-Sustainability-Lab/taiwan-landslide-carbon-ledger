# -*- coding: utf-8 -*-
"""The central ledger recomputed on the 6 m sub-cells of subcell_overlap.py (every sub-cell carries its own failure history), to measure
what the cell-level treatment of repeat failures (cell area = maximum yearly fraction; a later failure spread evenly over that area)
leaves out. Central parameters and stocks come from s08_ledger.py unchanged. Run from the working directory after s08_ledger.py and
subcell_overlap.py; reads checks/subcell_patterns.npz and writes checks/subcell_ledger.json."""
import json, os, numpy as np, pandas as pd
src = open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 's08_ledger.py'), encoding='utf8').read()
exec(src[:src.index('# ---- bootstrap: 10 km blocks')])            # cells, parameters, S_c, rate_c and the central cell-level run
z = np.load('checks/subcell_patterns.npz'); pc = z['cell'].astype(np.int64); pm = z['mask'].astype(np.int64); cnt = z['count'].astype(np.float64)
i = pos.reindex(pc).values; assert not np.isnan(i).any(); i = i.astype(np.int64)
SUBHA = 0.0036; w = cnt * SUBHA * S_c[i]; r = rate_c[i]
f = np.ones(len(pc)); touched = np.zeros(len(pc), bool); loss = np.zeros(22); gain = np.zeros(22); area_y = np.zeros(22); area_new = np.zeros(22)
for kk, y in enumerate(years):
    if touched.any():
        fn = np.minimum(1.0, f + r); gain[kk] = ((fn - f) * w)[touched].sum(); f = np.where(touched, fn, f)
    hit = ((pm >> kk) & 1).astype(bool); loss[kk] = (f[hit] * w[hit]).sum(); area_y[kk] = cnt[hit].sum() * SUBHA; area_new[kk] = cnt[hit & ~touched].sum() * SUBHA
    f[hit] = 0.0; touched |= hit
deficit = ((1 - f) * w)[touched].sum()
# consistency of the sub-cell rasterisation with the frozen cell-year fractions
sub_cy = pd.concat([pd.DataFrame({'cell': pc[((pm >> kk) & 1).astype(bool)], 'year': y, 'n': cnt[((pm >> kk) & 1).astype(bool)]}) for kk, y in enumerate(years)]).groupby(['cell', 'year']).n.sum().reset_index()
m = CY[['cell', 'year', 'frac']].merge(sub_cy, on=['cell', 'year'], how='outer'); m['fs'] = m.n.fillna(0) / 25
un = pd.Series(cnt, index=pc).groupby(level=0).sum() / 25; mx = pd.Series(L.a.values, index=L.cell.values)
O = {'cell_level': {'loss': float(loss_c.sum()), 'gain': float(gain_c.sum()), 'deficit': float(def_c), 'loss_2009': float(loss_c[5]), 'area_ha': float(area.sum())},
     'subcell': {'loss': float(loss.sum() / 1e6), 'gain': float(gain.sum() / 1e6), 'deficit': float(deficit / 1e6), 'loss_2009': float(loss[5] / 1e6), 'union_ha': float(cnt.sum() * SUBHA),
                 'sum_years_ha': float(area_y.sum()), 'first_time_ha': float(area_new.sum()), 'refailed_ha': float(area_y.sum() - area_new.sum())},
     'loss_by_year_subcell': {int(y): float(v / 1e6) for y, v in zip(years, loss)}, 'loss_by_year_cell': {int(y): float(v) for y, v in zip(years, loss_c)},
     'gain_by_year_subcell': {int(y): float(v / 1e6) for y, v in zip(years, gain)},
     'check': {'rows_frozen': int(len(CY)), 'rows_subcell': int(len(sub_cy)), 'max_abs_diff_frac': float((m.frac.fillna(0) - m.fs).abs().max()), 'share_identical': float(((m.frac.fillna(0) - m.fs).abs() < 1e-6).mean()),
               'frozen_sum_ha': float(CY.frac.sum() * 0.09), 'subcell_sum_ha': float(m.fs.sum() * 0.09), 'cells_union_gt_max': int((un.reindex(mx.index) - mx > 1e-6).sum()), 'cells_union_lt_max': int((un.reindex(mx.index) - mx < -1e-6).sum())}}
for k in ('loss', 'gain', 'deficit', 'loss_2009'): O['subcell'][k + '_rel'] = O['subcell'][k] / O['cell_level'][k] - 1
O['subcell']['union_rel'] = O['subcell']['union_ha'] / O['cell_level']['area_ha'] - 1; O['subcell']['offset_pct'] = 100 * O['subcell']['gain'] / O['subcell']['loss']
json.dump(O, open('checks/subcell_ledger.json', 'w'), indent=1); print(json.dumps({k: O[k] for k in ('cell_level', 'subcell', 'check')}, indent=1))
