# -*- coding: utf-8 -*-
"""Supporting quantities quoted in the manuscript that are not part of the tables of s09_tables.py:
provenance of the cells with a pre-failure canopy height, share of the loss in the years without such cells, denominators of the
2009 comparison with the national inventory, loss on cells that the fourth-inventory map delineates as forest stands, cell-level
bounds of the area affected by repeat failures, zero-height GEDI footprints, and the years since failure covered by the
recovery-rate sample. Run from the working directory after s08_ledger.py; writes checks/supporting_checks.json."""
import json, os, numpy as np, pandas as pd
D = 'v2'; TG = {1: 'BL', 2: 'CF', 4: 'MX', 3: 'BB', 5: 'BB', 6: 'BB'}; OUT = {}
A = pd.read_parquet(D + '/cells.parquet')
A['tg'] = A.type_nb.map(TG); A['tcb'] = np.digitize(A.tc2000.fillna(0), [25.001, 50.001, 75.001, 90.001])
A['blk'] = (A.x // 10000).astype(int) * 1000 + (A.y // 10000).astype(int); A['iy'] = np.floor(A.t_chm)
R = A[A.is_ref & A.chm.notna() & A.t_chm.notna()]
r1 = R.groupby(['blk', 'iy', 'tg']).chm.agg(href_t='mean', n_t='size').reset_index(); r2 = R.groupby(['blk', 'iy']).chm.agg(href_a='mean', n_a='size').reset_index()
A = A.merge(r1, on=['blk', 'iy', 'tg'], how='left').merge(r2, on=['blk', 'iy'], how='left'); A['href'] = np.where(A.n_t >= 30, A.href_t, np.where(A.n_a >= 30, A.href_a, np.nan)); A['xr'] = A.chm / A.href
L = A[~A.is_ref]; core = L[(L.a >= 0.8) & L.xr.notna() & L.tg.notna()]
pre = core[core.t_chm < core.t_first_before].copy()
# ---- provenance of the pre-failure cells and share of the loss in the years before any of them failed
OUT['pre'] = {'n': int(len(pre)), 'first_min': int(pre['first'].min()), 'by_first': {int(k): int(v) for k, v in pre['first'].value_counts().sort_index().items()},
              'share_2024_2025': float(pre['first'].isin([2024, 2025]).mean()), 'share_2024': float((pre['first'] == 2024).mean()), 'share_2025': float((pre['first'] == 2025).mean())}
LA = pd.read_csv(D + '/ledger_annual.csv')
OUT['loss'] = {'total': float(LA.loss.sum()), 'share_2004_2010': float(LA[LA.year <= 2010].loss.sum() / LA.loss.sum()), 'share_2004_2009': float(LA[LA.year <= 2009].loss.sum() / LA.loss.sum()),
               'loss_2004_2024': float(LA[LA.year <= 2024].loss.sum()), 'nir_dist_2004_2024': float(LA[LA.year <= 2024].nir_disturbance.sum()),
               'nir_removal_mean_2004_2024': float(LA[LA.year <= 2024].nir_removal.mean()), 'nir_removal_2009': float(LA[LA.year == 2009].nir_removal.iloc[0]), 'loss_2009': float(LA[LA.year == 2009].loss.iloc[0])}
OUT['loss']['pct_2009_of_mean'] = OUT['loss']['loss_2009'] / OUT['loss']['nir_removal_mean_2004_2024']; OUT['loss']['pct_2009_of_2009'] = OUT['loss']['loss_2009'] / OUT['loss']['nir_removal_2009']
OUT['loss']['mean_annual_pct'] = float(LA[LA.year <= 2024].loss.mean() / LA[LA.year <= 2024].nir_removal.mean())
# ---- loss on cells that the fourth-inventory map delineates as forest stands (same span as the inventory series, 2004-2024)
Bk = pd.read_csv(D + '/ledger_breakdown.csv'); o = Bk[(Bk.dim == 'origin') & (Bk.year <= 2024)].groupby('class').loss_Mt.sum(); un = 'not mapped as forest stand'
OUT['stand'] = {'loss_2004_2024_all': float(o.sum()), 'loss_2004_2024_not_stand': float(o[un]), 'loss_2004_2024_stand': float(o.sum() - o[un]), 'ratio_all': float(o.sum() / OUT['loss']['nir_dist_2004_2024']),
                'ratio_stand': float((o.sum() - o[un]) / OUT['loss']['nir_dist_2004_2024']), 'loss_22yr_not_stand': float(Bk[(Bk.dim == 'origin') & (Bk['class'] == un)].loss_Mt.sum())}
# ---- repeat failures inside a cell: nested (maximum) and disjoint (sum, capped at 1) bounds of the affected area
CY = pd.read_parquet('v1/cell_year_events.parquet'); g = CY.groupby('cell').frac
mx = g.max(); sm = g.sum().clip(upper=1.0); ny = g.size()
OUT['area'] = {'sum_years_ha': float(CY.frac.sum() * 0.09), 'max_ha': float(mx.sum() * 0.09), 'capped_sum_ha': float(sm.sum() * 0.09), 'diff_ha': float((sm - mx).sum() * 0.09), 'diff_pct': float((sm - mx).sum() / mx.sum()),
               'cells': int(len(mx)), 'cells_2plus': int((ny >= 2).sum()), 'cells_2plus_with_diff': int(((sm - mx) > 1e-6).sum()), 'area_in_repeat_cells_max_ha': float(mx[ny >= 2].sum() * 0.09)}
# ---- GEDI: broadleaf reference footprints with a canopy height of exactly 0 m, and the lowest height bin with and without them
G = pd.read_parquet(D + '/gedi_l4a_joined.parquet'); G['tg'] = G.type.map(TG); G['sb'] = np.digitize(G.slope.fillna(0), [10, 20, 30, 40])
bl = G[G.tg.notna() & ~G.ls5 & G.chm.notna()]; bl = bl[bl.tg == 'BL']
OUT['gedi'] = {'n_BL': int(len(bl)), 'n_zero': int((bl.chm == 0).sum()), 'n_le2': int((bl.chm <= 2).sum()), 'n_0_2_excl0': int(((bl.chm > 0) & (bl.chm <= 2)).sum()), 'n_gt30': int((bl.chm > 30).sum()),
               'le2_by_slope': bl[bl.chm <= 2].groupby('sb').agbd.mean().round(2).tolist(), 'excl0_by_slope': bl[(bl.chm > 0) & (bl.chm <= 2)].groupby('sb').agbd.mean().round(2).tolist(),
               'zero_by_slope': bl[bl.chm == 0].groupby('sb').agbd.mean().round(2).tolist(), 'n_le2_by_slope': bl[bl.chm <= 2].groupby('sb').size().tolist()}
# ---- years since failure covered by the recovery-rate sample
post = core[(core.t_chm > core.t_last_after) & (core.nyears == 1)].copy(); post['age'] = post.t_chm - post.t_last; F = post[post.tcb >= 3]
OUT['age'] = {'n': int(len(F)), 'min': float(F.age.min()), 'max': float(F.age.max()), 'p50': float(F.age.median()), 'p95': float(F.age.quantile(0.95)), 'p99': float(F.age.quantile(0.99)), 'share_gt12': float((F.age > 12).mean()), 'share_gt16': float((F.age > 16).mean()),
              'n_by_bin': {str(k): int(v) for k, v in pd.cut(F.age, [0, 2, 4, 8, 12, 16, 30]).value_counts().sort_index().items()}}
os.makedirs('checks', exist_ok=True)
json.dump(OUT, open('checks/supporting_checks.json', 'w'), indent=1, ensure_ascii=False); print(json.dumps(OUT, indent=1)[:3000])
