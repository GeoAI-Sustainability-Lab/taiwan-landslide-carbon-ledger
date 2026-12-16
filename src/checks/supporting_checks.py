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
# ---- cut points of the 2000 tree-cover classes (upper bounds inclusive: 0-25, 26-50, 51-75, 76-90, 91-100 %) and event areas at the cut points
tc = A.set_index('cell').tc2000.fillna(0).reindex(CY.cell.values).values; ha = CY.frac.values * 0.09; yr = CY.year.values
OUT['tree_cover'] = {'integer_percent': bool((A.tc2000.dropna() % 1 == 0).all()), 'area_gt75_ha': float(ha[tc > 75].sum()), 'area_ge75_ha': float(ha[tc >= 75].sum()), 'area_le25_ha': float(ha[tc <= 25].sum()), 'area_lt25_ha': float(ha[tc < 25].sum()),
                     'area_ge30_ha': float(ha[tc >= 30].sum()), 'area_lt30_ha': float(ha[tc < 30].sum())}
# ---- catalogue areas in the windows compared with the forest-cover area deducted by the national inventory from 2010 onwards
w = lambda a, b, m=True: float(ha[(yr >= a) & (yr <= b) & m].sum())
OUT['windows'] = {'area_2009_2024_ha': w(2009, 2024), 'area_2009_2024_gt75_ha': w(2009, 2024, tc > 75), 'area_2010_2024_ha': w(2010, 2024), 'area_2010_2024_gt75_ha': w(2010, 2024, tc > 75), 'area_2009_ha': w(2009, 2009), 'area_2009_gt75_ha': w(2009, 2009, tc > 75)}
# ---- interval between the canopy-height image and the pre-event image of the first failure, and what the image shows by interval class
P = json.load(open(D + '/parameters.json')); gap = pre.t_first_before - pre.t_chm; x0m = pre.tg.map(P['x0']); rho_i = ((pre.xr - x0m) / (1 - x0m)).clip(lower=0)
qa = pre.assign(gap=gap, rho_i=rho_i); qa = qa[qa.tcb >= 3]; qa = qa.assign(gb=pd.cut(qa.gap, [0, 2, 5, 8, 11, 16]))      # the cells of Table S3 (tree cover > 75%, four groups)
q = qa[qa.tg != 'BB']                                                                                                      # the three tree groups
OUT['pre_interval'] = {'median_yr': float(gap.median()), 'share_gt5yr': float((gap > 5).mean()), 'min_yr': float(gap.min()), 'max_yr': float(gap.max()), 'image_year_min': int(np.floor(pre.t_chm.min())), 'image_year_max': int(np.floor(pre.t_chm.max())),
                       'n_le5yr': int((gap <= 5).sum()), 'n_gt5yr': int((gap > 5).sum()), 'share_failing_2011_2023_in_le5yr': float((pre[gap <= 5]['first'] <= 2023).mean()), 'share_failing_2024_2025_in_gt5yr': float((pre[gap > 5]['first'] >= 2024).mean()),
                       'gt75_by_class': {str(k): {'n': int(len(d)), 'rho': float(d.rho_i.mean()), 'chm': float(d.chm.mean()), 'href': float(d.href.mean()), 'share_lt2m': float((d.chm < 2).mean())} for k, d in qa.groupby('gb', observed=True)},
                       'gt75_n': int(len(qa)), 'gt75_n_in_classes': int(qa.gb.notna().sum()),
                       'trees_gt75_by_class': {str(k): {'n': int(len(d)), 'rho': float(d.rho_i.mean()), 'chm': float(d.chm.mean()), 'href': float(d.href.mean()), 'share_lt2m': float((d.chm < 2).mean())} for k, d in q.groupby('gb', observed=True)},
                       'trees_gt75_le5yr': {'n': int((q.gap <= 5).sum()), 'rho': float(q[q.gap <= 5].rho_i.mean()), 'share_lt2m': float((q[q.gap <= 5].chm < 2).mean())},
                       'trees_gt75_gt5yr': {'n': int((q.gap > 5).sum()), 'rho': float(q[q.gap > 5].rho_i.mean()), 'share_lt2m': float((q[q.gap > 5].chm < 2).mean())},
                       'trees_gt75_by_cohort_and_interval': {f'{c} {i}': {'n': int(len(d)), 'rho': float(d.rho_i.mean())} for (c, i), d in q.assign(c=np.where(q['first'] >= 2024, '2024-2025', '2011-2023'), i=np.where(q.gap > 5, '>5 yr', '<=5 yr')).groupby(['c', 'i'])}}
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
