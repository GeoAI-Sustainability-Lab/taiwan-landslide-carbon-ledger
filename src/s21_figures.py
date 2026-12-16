# -*- coding: utf-8 -*-
"""s21: Figures 1, 2, 3, 5, 6 and 8 and Figures S1-S4 (English labels), drawn at the printed width of a full-width figure
(176 mm): titles above the panels and legends below them; every text >= 8 pt in an Arial-metric sans-serif (Liberation Sans) and every
line >= 0.5 pt; Fig. 8 with short, grouped setting names (the numbers (1)-(12) are those of Methods 2.8 and Table S8). Each figure
passes figcheck (text size, text/text, text/data and legend/data overlaps; figures/layout_check_main.json). Figure 2 is a schematic;
all other panels are computed from the outputs in v2/."""
import json, os, numpy as np, pandas as pd, shapefile
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch, FancyBboxPatch, FancyArrowPatch
from matplotlib.lines import Line2D
from matplotlib.colors import LogNorm
from matplotlib.path import Path as MPath
from matplotlib.transforms import blended_transform_factory
import matplotlib.patheffects as pe, pyproj
from figcheck import check
TOWGS = pyproj.Transformer.from_crs(3826, 4326, always_xy=True)
D = 'v2'; FIG = 'figures'; os.makedirs(FIG, exist_ok=True)
from config import SRC
INK = '#222222'; MUTE = '#666666'; GRID = '#E3E3E3'; FS = 8.0; FWD = 176 / 25.4          # full-width figure of BMC journals (176 mm)
plt.rcParams.update({'pdf.fonttype': 42, 'ps.fonttype': 42, 'font.family': 'Liberation Sans', 'font.size': FS, 'axes.labelsize': FS, 'axes.titlesize': FS,
                     'xtick.labelsize': FS, 'ytick.labelsize': FS, 'legend.fontsize': FS, 'legend.title_fontsize': FS, 'figure.titlesize': FS,
                     'mathtext.fontset': 'custom', 'mathtext.rm': 'Liberation Sans', 'mathtext.it': 'Liberation Sans:italic', 'mathtext.bf': 'Liberation Sans:bold', 'mathtext.cal': 'Liberation Sans:italic', 'mathtext.sf': 'Liberation Sans',
                     'axes.linewidth': 0.6, 'axes.edgecolor': INK, 'axes.labelcolor': INK, 'text.color': INK, 'xtick.color': INK, 'ytick.color': INK,
                     'xtick.major.width': 0.6, 'ytick.major.width': 0.6, 'axes.spines.top': False, 'axes.spines.right': False, 'legend.frameon': False,
                     'axes.grid': False, 'savefig.dpi': 300})
COL = {'BL': '#009E73', 'CF': '#0072B2', 'MX': '#56B4E9', 'BB': '#E69F00', 'gain': '#CC79A7', 'official': '#D55E00'}
LAB = {'BL': 'Broadleaf', 'CF': 'Conifer', 'MX': 'Conifer-broadleaf mixed', 'BB': 'Bamboo and bamboo mixed'}; GS = ['BL', 'CF', 'MX', 'BB']; MK = {'BL': 'o', 'CF': 's', 'MX': '^', 'BB': 'D'}
S = json.load(open(D + '/ledger_summary.json')); P = json.load(open(D + '/parameters.json')); Q = json.load(open(D + '/support_stats.json'))
T = pd.read_csv(D + '/ledger_annual.csv'); years = T.year.values
ISSUES = {}
def save(fig, name, **kw):
    ISSUES[name] = check(fig, name, **kw)
    fig.savefig(f'{FIG}/{name}.png', dpi=300, bbox_inches='tight', pad_inches=0.03, facecolor='white'); fig.savefig(f'{FIG}/{name}.pdf', bbox_inches='tight', pad_inches=0.03, facecolor='white'); plt.close(fig)
def panel(ax, s, x=-0.13, y=1.03): ax.text(x, y, s, transform=ax.transAxes, fontsize=10, fontweight='bold', va='bottom')
def hgrid(ax, axis='y'): ax.grid(True, axis=axis, color=GRID, lw=0.5, ls='-'); ax.set_axisbelow(True)
def overlay(t): t._overlay = True; return t
SIZE = ['<1', '1–3', '3–10', '10–30', '30–100', '≥100']

# ---------------- Fig. 1: maps and annual catalogued area ----------------
sf = shapefile.Reader(SRC + '/Reference_Boundaries/NaturalEarth_admin_10m/ne_10m_admin_0_countries.shp', encoding='latin1')
fld = [f[0] for f in sf.fields[1:]]; ia = fld.index('ADM0_A3'); tw = [s for s, r in zip(sf.shapes(), sf.records()) if r[ia] == 'TWN'][0]
def outline(a_):
    pts = np.array(tw.points); parts = list(tw.parts) + [len(pts)]
    for k in range(len(parts) - 1): a_.plot(pts[parts[k]:parts[k + 1], 0], pts[parts[k]:parts[k + 1], 1], color=INK, lw=0.6, zorder=5)
mp = pd.read_csv(D + '/map_loss_0p05deg.csv')
FW = FWD; L, R, G = 0.72, FWD - 0.10, 0.34; WM = (R - L - G) / 2
LON0, LON1, LAT0, LAT1 = 119.95, 122.05, 21.8, 25.4; ASP = 1 / np.cos(np.radians(23.6)); HM = WM * (LAT1 - LAT0) * ASP / (LON1 - LON0)
YC0, HC = 0.70, 1.40; YCB = YC0 + HC + 0.70; HCB = 0.10; YM0 = YCB + HCB + 0.27; FH = YM0 + HM + 0.20
fig = plt.figure(figsize=(FW, FH))
for j, (colm, cmap, lab, vmin, vmax) in enumerate([('ha', 'Greys', 'Catalogued landslide area 2004–2025 (ha per 0.05° cell)', 3, 3000), ('kt', 'YlOrBr', 'Living-biomass loss 2004–2025 (kt CO$_2$ per 0.05° cell)', 1, 1000)]):
    x0m = L if j == 0 else R - WM
    ax = fig.add_axes([x0m / FW, YM0 / FH, WM / FW, HM / FH]); d = mp.assign(kt=mp.loss_t / 1e3); d = d[d[colm] >= vmin * 0.3]
    sc = ax.scatter(d.gx, d.gy, c=np.clip(d[colm], vmin, vmax), s=(WM / (LON1 - LON0) * 0.05 * 72) ** 2 * 0.92, marker='s', cmap=cmap, norm=LogNorm(vmin, vmax), linewidths=0, zorder=3)
    outline(ax); ax.set_xlim(LON0, LON1); ax.set_ylim(LAT0, LAT1); ax.set_aspect(ASP, adjustable='box')
    ax.set_xticks([120, 121, 122]); ax.set_yticks([22, 23, 24, 25]); ax.grid(True, color='#BBBBBB', lw=0.5, ls='-', zorder=1); ax.set_axisbelow(True)
    ax.set_xticklabels(['120°E', '121°E', '122°E']); ax.set_yticklabels(['22°N', '23°N', '24°N', '25°N'] if j == 0 else [])
    for sp in ax.spines.values(): sp.set_visible(True)
    cax = fig.add_axes([x0m / FW, YCB / FH, WM / FW, HCB / FH]); cb = fig.colorbar(sc, cax=cax, orientation='horizontal'); cb.set_label(lab, fontsize=FS); cb.outline.set_linewidth(0.5)
    fig.text((0.06 if j == 0 else x0m - 0.02) / FW, (YM0 + HM + 0.03) / FH, 'ab'[j], fontsize=10, fontweight='bold', va='bottom', ha='left')
    x0s = 120.03; y0s = 25.18; ln = 100 / (111.32 * np.cos(np.radians(22))); ax.plot([x0s, x0s + ln], [y0s, y0s], color=INK, lw=1.2, zorder=6); ax.text(x0s + ln / 2, y0s + 0.05, '100 km', ha='center', fontsize=FS, zorder=6)
    if j == 0:   # windows of the two case sites (Figs 4 and 7)
        for (r0_, r1_, c0_, c1_), lab_ in (((3650, 3900, 5380, 5640), 'Fig. 4'), ((7500, 7800, 2300, 2700), 'Fig. 7')):
            xs_ = 151050.0 + np.array([c0_, c1_, c1_, c0_, c0_]) * 30; ys_ = 2798910.0 - np.array([r0_, r0_, r1_, r1_, r0_]) * 30; lo_, la_ = TOWGS.transform(xs_, ys_)
            ax.plot(lo_, la_, color=INK, lw=0.9, zorder=7, path_effects=[pe.Stroke(linewidth=2.0, foreground='white'), pe.Normal()])
            if lab_ == 'Fig. 4': ax.text(lo_.max() + 0.09, la_.mean() - 0.02, lab_, ha='left', va='center', fontsize=FS, zorder=7)      # in the sea east of the window
            else:                                                                                                            # empty strip west of the cells
                ax.text(120.22, 23.39, lab_, ha='left', va='center', fontsize=FS, zorder=7)
                ax.plot([120.475, lo_.min()], [23.385, la_.max()], color=INK, lw=0.6, zorder=7, solid_capstyle='butt')
ax = fig.add_axes([L / FW, YC0 / FH, (R - L) / FW, HC / FH]); B = pd.read_csv(D + '/ledger_breakdown.csv'); tc = B[B.dim == 'treecover2000'].pivot_table(index='year', columns='class', values='area_ha', aggfunc='sum').reindex(years).fillna(0)
shades = ['#E0E0E0', '#BDBDBD', '#969696', '#636363', '#252525']; bot = np.zeros(len(years))
for c_, sh in zip(['0-25', '25-50', '50-75', '75-90', '90-100'], shades):
    ax.bar(years, tc[c_].values / 1e3, bottom=bot, color=sh, width=0.78, edgecolor='white', linewidth=0.5, label=('>90' if c_ == '90-100' else c_.replace('-', '–')) + '%'); bot += tc[c_].values / 1e3
for y in (2007, 2009, 2016, 2024): ax.text(y, bot[y - 2004] + 0.6, f'{bot[y - 2004]:.1f}', ha='center', fontsize=FS)
ax.set_ylabel('Catalogued landslide area\n(10$^3$ ha yr$^{-1}$)'); ax.set_xticks(years[::2]); ax.set_xlim(2003.3, 2025.7); ax.set_ylim(0, 42); hgrid(ax)
ax.legend(title='Tree cover in 2000', ncol=5, loc='upper center', bbox_to_anchor=(0.5, -0.19), columnspacing=1.4, handlelength=1.2, borderaxespad=0)
fig.text(0.06 / FW, (YC0 + HC + 0.03) / FH, 'c', fontsize=10, fontweight='bold', va='bottom', ha='left')
save(fig, 'Fig1_maps_area')

# ---------------- Fig. 2: workflow (schematic; nouns only; box size = role; colours = data origin) ----------------
YB = -1.8; FH2 = 4.35 * (79.5 - YB) / 73.0                                       # extra strip below the diagram for the legend
W2 = FWD - 0.10; fig, ax = plt.subplots(figsize=(W2, FH2)); fig.subplots_adjust(0, 0, 1, 1); ax.set_xlim(-0.5, 127.5); ax.set_ylim(YB, 79.5); ax.axis('off')
C_IN, C_NIR, C_CHK, C_DER = '#E4E4E4', '#F7D3BA', '#ECECCF', '#FFFFFF'
E_CHK, E_NIR = '#7A7A14', '#D55E00'
def box(xc, yc, w, h, txt, fc, lw=0.7, ec=INK, ls='-'):
    ax.add_patch(FancyBboxPatch((xc - w / 2, yc - h / 2), w, h, boxstyle='round,pad=0.15,rounding_size=0.9', fc=fc, ec=ec, lw=lw, ls=ls, zorder=3))
    ax.text(xc, yc, txt, ha='center', va='center', fontsize=FS, linespacing=1.3, zorder=4)
def oarr(pts, dashed=False, hops=(), r=1.25):
    """Orthogonal connector through the corner points pts, arrow head at the last point; a small semicircle (hop) lifts the line over each crossing."""
    ry = r * (W2 / 128.0) / (FH2 / (79.5 - YB))
    v = [pts[0]]
    for (x0, y0), (x1, y1) in zip(pts[:-1], pts[1:]):
        if y0 == y1:
            for xc, yc in sorted([h for h in hops if abs(h[1] - y0) < 1e-9 and min(x0, x1) < h[0] < max(x0, x1)], key=lambda h: h[0], reverse=x1 < x0):
                sgn = 1 if x1 > x0 else -1
                th = np.linspace(np.pi, 0, 17) if sgn > 0 else np.linspace(0, np.pi, 17)
                v += [(xc - sgn * r, y0)] + [(xc + r * np.cos(t), y0 + ry * np.sin(t)) for t in th] + [(xc + sgn * r, y0)]
        v.append((x1, y1))
    ax.add_patch(FancyArrowPatch(path=MPath(v), arrowstyle='-|>', mutation_scale=7.5, lw=0.75 if not dashed else 0.9, color=INK if not dashed else E_CHK,
                                 linestyle=(0, (3.2, 2.2)) if dashed else '-', joinstyle='miter', capstyle='butt', zorder=2))
X = [12.5, 38, 63.5, 89, 115.5]; W, H = 23.5, 8.6; WC, HC2 = 22.0, 7.2; R1, R2, R3, R4, R5 = 73.5, 58.5, 45.5, 28.5, 13.5
top = lambda y, h=H: y + h / 2; bot = lambda y, h=H: y - h / 2; DSH = (0, (3.2, 1.6))
for x, t in zip(X[:4], ['Event-based landslide\ncatalogue 2004–2025', 'Forest inventory maps\nvolume, forest type', 'Tree cover 2000\nGlobal Forest Change', 'Canopy height CHMv2\nimages 2010–2019']):
    box(x, R1, W, H, t, C_IN)
GX0, GX1, GH = X[0] - W / 2, X[3] + W / 2, 9.6
box((GX0 + GX1) / 2, R2, GX1 - GX0, GH, '30 m grid cells: landslide area A, failure date, stand stock S,\nforest type g, tree-cover class c, relative canopy height x', C_DER)
for x in X[:4]: oarr([(x, bot(R1)), (x, R2 + GH / 2)])
box(X[4], R2, WC, HC2, 'GEDI L4A footprints\n2019–2025', C_CHK, ec=E_CHK, lw=0.9, ls=DSH); oarr([(X[4] - WC / 2, R2 - 2.2), (GX1, R2 - 2.2)], dashed=True)
box(X[2], R3, W, H, 'Pre-failure biomass\nratio ρ', C_DER); box(X[3], R3, W, H, 'Recovery rate k and\nbare-scar baseline x$_0$', C_DER)
oarr([(X[2], R2 - GH / 2), (X[2], top(R3))]); oarr([(X[3], R2 - GH / 2), (X[3], top(R3))])
LX0, LX1 = X[0] - W / 2, X[1] + W / 2; LH = 12.0; LXC = (LX0 + LX1) / 2; YCH = 37.6
box(LXC, R4, LX1 - LX0, LH, 'Annual living-biomass ledger 2004–2025\nloss L · re-accumulation G\nunrecovered stock D', C_DER, lw=1.5)
oarr([(LXC, R2 - GH / 2), (LXC, R4 + LH / 2)])
oarr([(X[2] - W / 2, R3), (LX1 - 9.0, R3), (LX1 - 9.0, R4 + LH / 2)])
oarr([(X[3] - 6.0, bot(R3)), (X[3] - 6.0, YCH), (LX1 - 3.0, YCH), (LX1 - 3.0, R4 + LH / 2)], hops=[(X[2], YCH)])
box(X[2], R4, WC, HC2, 'Photo points, third\ninventory 1990–1994', C_CHK, ec=E_CHK, lw=0.9, ls=DSH); box(X[3], R4, WC, HC2, 'Annual landslide\nmaps 2017–2024', C_CHK, ec=E_CHK, lw=0.9, ls=DSH)
oarr([(X[2], R4 + HC2 / 2), (X[2], bot(R3))], dashed=True); oarr([(X[3], R4 + HC2 / 2), (X[3], bot(R3))], dashed=True)
box(X[0], R5, W, H, f"95% intervals and\n{len(S['variants']) - 1} alternative settings", C_DER); box(X[1], R5, W, H, 'National greenhouse\ngas inventory 2026', C_NIR, ec=E_NIR, lw=0.9); box(X[2], R5, W, H, 'Inventory comparison', C_DER)
oarr([(X[0], R4 - LH / 2), (X[0], top(R5))])
oarr([(LX1 - 3.0, R4 - LH / 2), (LX1 - 3.0, 20.4), (X[2] - 6.0, 20.4), (X[2] - 6.0, top(R5))])
oarr([(X[1] - W / 2, R5), (X[0] + W / 2, R5)]); oarr([(X[1] + W / 2, R5), (X[2] - W / 2, R5)])
lg = [Patch(fc=C_IN, ec=INK, lw=0.7, label='Input data'), Patch(fc=C_NIR, ec=E_NIR, lw=0.9, label='National inventory data'), Patch(fc=C_CHK, ec=E_CHK, lw=0.9, ls=(0, (3.2, 1.6)), label='Independent data for checks'),
      Patch(fc=C_DER, ec=INK, lw=0.7, label='Derived quantity'), Patch(fc=C_DER, ec=INK, lw=1.5, label='Ledger, main output'),
      Line2D([], [], color=INK, lw=0.75, label='Calculation'), Line2D([], [], color=E_CHK, lw=0.9, ls=(0, (3.2, 2.2)), label='Independent check')]
ax.legend(handles=lg, loc='lower center', bbox_to_anchor=(0.5, 0.0), ncol=4, handlelength=1.8, handleheight=1.1, columnspacing=1.6, labelspacing=0.5, borderaxespad=0.2)
save(fig, 'Fig2_workflow_schematic', arrows=True)

# ---------------- Fig. 3: pre-failure relative biomass ----------------
fig, axs = plt.subplots(1, 4, figsize=(FWD, 2.75), sharey=True, gridspec_kw={'wspace': 0.18, 'left': 0.095, 'right': 0.99}); xs = np.array([12.5, 37.5, 62.5, 82.5, 95.0])
for j, g in enumerate(GS):
    ax = axs[j]; r = np.array(P['rho'][g]); ci = np.array(P['rho_ci'][g]); rr = np.array(P['rho_ref'][g]); n = P['n_pre'][g]
    ax.plot(xs, rr, '-', color='#888888', lw=1.0, marker=MK[g], ms=4, mfc='white', mec='#888888', mew=0.8, label='Never-catalogued forest', zorder=2)
    ax.errorbar(xs, r, yerr=[r - ci[:, 0], ci[:, 1] - r], fmt='-', color=COL[g], lw=1.2, marker=MK[g], ms=4.5, mec='white', mew=0.6, capsize=2, elinewidth=0.8, label='Cells before failure', zorder=3)
    ax.axhline(1, color=INK, lw=0.5); ax.set_xticks([0, 25, 50, 75, 100]); ax.set_xticks([90], minor=True); ax.set_title(f"{LAB[g]}\nn = {sum(n):,}".replace(',', '\u2009')); ax.set_ylim(0, 1.3); ax.set_xlim(0, 100); hgrid(ax)
    if j == 0: ax.set_ylabel('Relative biomass before failure, $\\rho$\n(local reference forest = 1)')
fig.supxlabel('Tree cover in 2000 (%)', fontsize=FS, y=-0.02)
fig.legend(handles=[Line2D([], [], color=INK, marker='o', ms=4.5, mec='white', mew=0.6, lw=1.2, label='Cells before their first catalogued failure (colour and marker by forest type)'), Line2D([], [], color='#888888', marker='o', ms=4, mfc='white', mec='#888888', mew=0.8, lw=1.0, label='Never-catalogued forest')], loc='upper center', ncol=2, bbox_to_anchor=(0.5, -0.09), handlelength=2)
save(fig, 'Fig3_prefailure_stature')

# ---------------- Fig. 5: ledger ----------------
fig, ax = plt.subplots(2, 1, figsize=(FWD, 6.5), sharex=True, gridspec_kw={'hspace': 0.09, 'height_ratios': [1.3, 1], 'left': 0.105, 'right': 0.975})
bot = np.zeros(len(years))
for g in GS:
    v = T['loss_' + g].values; ax[0].bar(years, -v, bottom=-bot, color=COL[g], width=0.78, edgecolor='white', linewidth=0.5, label=LAB[g] + ' (loss)', zorder=3); bot += v
ax[0].errorbar(years, -T.loss, yerr=[T.loss_hi - T.loss, T.loss - T.loss_lo], fmt='none', ecolor=INK, elinewidth=0.6, capsize=1.6, zorder=4)
ax[0].bar(years, T.gain, color=COL['gain'], width=0.78, edgecolor='white', linewidth=0.5, hatch='////', label='Re-accumulation on earlier scars', zorder=3)
ax[0].errorbar(years, T.gain, yerr=[T.gain - T.gain_lo, T.gain_hi - T.gain], fmt='none', ecolor=INK, elinewidth=0.6, capsize=1.6, zorder=4)
big = T.nir_disturbance.fillna(0).values >= 0.05; ax[0].plot(years[big], -T.nir_disturbance.values[big], ls='none', marker='D', ms=4.6, mfc=COL['official'], mec='white', mew=0.6, label='Disturbance loss in the national inventory (years ≥ 0.05 Mt)', zorder=5)
ax[0].axhline(0, color=INK, lw=0.6, zorder=2)
for y in (2007, 2009, 2016, 2024): ax[0].text(y, -T.loss_hi[y - 2004] - 0.22, f'{T.loss[y - 2004]:.2f}', ha='center', va='top')
ax[0].text(2009.62, -2.535, '2.54', va='center', color=INK)
ax[0].set_ylabel('Living-biomass stock change (Mt CO$_2$ yr$^{-1}$)'); ax[0].set_ylim(-10.6, 1.2); hgrid(ax[0]); panel(ax[0], 'a', x=-0.085, y=0.99)
bt = np.load(D + '/bootstrap.npz'); cum = np.cumsum(T.gain.values - T.loss.values); cb_ = np.percentile(np.cumsum(bt['gain'] - bt['loss'], 1), [2.5, 97.5], 0)
ax[1].fill_between(years, cb_[0], cb_[1], color='#D9D9D9', lw=0, zorder=2, label='95% interval'); ax[1].plot(years, cum, '-', color=INK, lw=1.3, marker='o', ms=2.6, label='Net change, central estimate', zorder=4)
ax[1].plot(years, -np.cumsum(T.loss.values), '--', color=INK, lw=1.0, label='Loss only, central estimate', zorder=3)
ax[1].plot(years[:-1], -np.cumsum(T.nir_disturbance.values[:-1]), '-', color=COL['official'], lw=1.3, marker='D', ms=3.0, mec='white', mew=0.5, label='Disturbance loss in the national inventory', zorder=4)
mn = lambda v: f'−{abs(v):.1f}'
ax[1].text(2025.35, cum[-1], mn(cum[-1]), va='center'); ax[1].text(2025.35, -T.loss.sum(), mn(T.loss.sum()), va='center'); ax[1].text(2024.35, -np.nansum(T.nir_disturbance.values) + 0.9, mn(np.nansum(T.nir_disturbance.values)), va='center')
ax[1].set_ylabel('Cumulative change\nsince 2004 (Mt CO$_2$)'); ax[1].set_xlabel('Year'); ax[1].set_xticks(years[::2]); ax[1].set_xlim(2003.3, 2026.5); ax[1].set_ylim(-16, 1); hgrid(ax[1]); panel(ax[1], 'b', x=-0.085, y=0.99)
fig.legend(handles=[Patch(fc=COL[g], ec='white', lw=0.5, label=LAB[g] + ' (loss)') for g in GS] + [Patch(fc=COL['gain'], ec='white', lw=0.5, hatch='////', label='Re-accumulation on earlier scars'),
                    Line2D([], [], color=COL['official'], lw=1.3, marker='D', ms=4.6, mfc=COL['official'], mec='white', mew=0.5, label='Disturbance loss in the national inventory'),
                    Line2D([], [], color=INK, lw=1.3, marker='o', ms=2.6, label='Net change, central estimate'), Line2D([], [], color=INK, lw=1.0, ls='--', label='Loss only, central estimate'),
                    Patch(fc='#D9D9D9', ec='none', label='95% interval of the net change')], loc='upper center', bbox_to_anchor=(0.54, 0.035), ncol=3, handlelength=1.8, columnspacing=1.4)
save(fig, 'Fig5_ledger')

# ---------------- Fig. 6: recovery ----------------
rb = pd.read_csv(D + '/recovery_bins.csv'); sg = pd.read_csv(D + '/size_gradient.csv'); pt = pd.read_csv(D + '/persistence_2009_by_type.csv')
fig, axs = plt.subplots(2, 2, figsize=(FWD, 5.9), gridspec_kw={'hspace': 0.46, 'wspace': 0.34, 'left': 0.105, 'right': 0.985}); tt = np.linspace(0, 16, 30)
ax = axs[0, 0]
for g in GS:
    b_ = rb[(rb.tg == g) & (rb.n >= 100)]; ax.plot(b_.age, b_.x, ls='none', marker=MK[g], ms=4.5, mfc=COL[g], mec='white', mew=0.6, zorder=3)
    am = np.average(b_.age, weights=b_.n); xm = np.average(b_.x, weights=b_.n); ax.plot(tt, xm + P['k'][g] * (tt - am), '-', color=COL[g], lw=1.1, zorder=2)
ax.set_xlim(0, 16); ax.set_ylim(0, 1.0); ax.set_yticks(np.arange(0, 1.01, 0.2)); ax.set_xlabel('Years since failure at the image date'); ax.set_ylabel('Relative canopy height on scars\n(local reference forest = 1)'); hgrid(ax); panel(ax, 'a', x=-0.2)
ax = axs[0, 1]; xs = np.arange(6)
ax.errorbar(xs, 100 * sg.k, yerr=[100 * (sg.k - sg.k_lo), 100 * (sg.k_hi - sg.k)], fmt='o', color=INK, ms=4.5, mec='white', mew=0.6, capsize=2.5, elinewidth=0.8, zorder=3); ax.axhline(0, color=INK, lw=0.5)
ax.set_xticks(xs); ax.set_xticklabels(SIZE); ax.set_xlabel('Area of the landslide polygon (ha)'); ax.set_ylabel('Recovery rate\n(% of reference height yr$^{-1}$)'); ax.set_ylim(-1.8, 2.2); hgrid(ax); panel(ax, 'b', x=-0.2)
ax = axs[1, 0]; yy = np.arange(2017, 2025)
for g in GS:
    r = pt[pt.tg == g].iloc[0]; v = np.array([100 * r[str(y)] for y in yy]); ax.plot(yy, v, '-', color=COL[g], lw=1.2, marker=MK[g], ms=4.5, mec='white', mew=0.6, zorder=3); ax.text(2024.3, v[-1], f'{v[-1]:.0f}', va='center')
ax.set_xlim(2016.6, 2025.0); ax.set_ylim(0, 80); ax.set_xlabel('Year of the official landslide map'); ax.set_ylabel('Scar cells of 2009 still mapped\nas landslide (%)'); hgrid(ax)
panel(ax, 'c', x=-0.2)
ax = axs[1, 1]; w = 0.36
ax.bar(xs - w / 2, 100 * sg.bare2017, w, color='white', edgecolor=INK, linewidth=0.7, label='Map of 2017', zorder=3); ax.bar(xs + w / 2, 100 * sg.bare2024, w, color=INK, edgecolor=INK, linewidth=0.7, label='Map of 2024', zorder=3)
ax.set_xticks(xs); ax.set_xticklabels(SIZE); ax.set_xlabel('Area of the landslide polygon (ha)'); ax.set_ylabel('Scar cells still mapped\nas landslide (%)'); ax.set_ylim(0, 50); hgrid(ax); panel(ax, 'd', x=-0.2)
fig.legend(handles=[Line2D([], [], color=COL[g], marker=MK[g], ms=4.5, mec='white', mew=0.6, lw=1.2, label=f"{LAB[g]} ($k$ = {100 * P['k'][g]:.2f}% yr$^{{-1}}$)") for g in GS]
                   + [Patch(fc='white', ec=INK, lw=0.7, label='Map of 2017'), Patch(fc=INK, ec=INK, lw=0.7, label='Map of 2024')], loc='upper center', bbox_to_anchor=(0.54, 0.035), ncol=3, handlelength=1.8, columnspacing=1.4)
save(fig, 'Fig6_recovery')

# ---------------- Fig. 8: alternative settings, short grouped names (numbers as in Methods 2.8 and Table S8) ----------------
V = S['variants']
ROWS = [('item', 'central', 'Central estimate'),
        ('head', None, 'Stock and biomass'),
        ('item', 'unadjusted stand stock (tree cover 2000 >= 30%)', '(1) Full stand stock'),
        ('item', 'reference stature for failures up to 2010', '(2) Reference-forest $\\rho$ to 2010'),
        ('item', 'stratum-mean stock for all cells', '(3) Stratum-mean stock'),
        ('item', 'quadratic biomass-height scaling', '(4) Quadratic height scaling'),
        ('head', None, 'Recovery rate'),
        ('item', 'recovery rate: within failure-year regression', '(5) Within failure year'),
        ('item', 'recovery rate: within image-year and size regression', '(6) Within image year and size'),
        ('item', 'recovery rate: level at 8-12 yr minus baseline', '(7) Mean at 8–12 yr'),
        ('item', 'scar-size-specific recovery', '(8) By size class'),
        ('item', 'recovery parameters including cells with repeated failures', '(9) Repeat failures included'),
        ('head', None, 'Cells for parameter estimation'),
        ('item', 'parameters from cells with landslide fraction >= 0.5', '(10) Fraction ≥ 0.5'),
        ('item', 'parameters from cells with landslide fraction >= 0.95', '(11) Fraction ≥ 0.95'),
        ('item', 'parameters from scar interiors (3x3 mean fraction >= 0.8)', '(12) Scar interiors'),
        ('head', None, 'Composition of the samples'),
        ('item', 'rho from cells first failing 2011-2023', '(13) $\\rho$: failures 2011–2023'),
        ('item', 'rho from cells first failing 2024-2025', '(14) $\\rho$: failures 2024–2025'),
        ('item', 'rho from images up to 5 yr before the pre-event image', '(15) $\\rho$: image ≤ 5 yr before'),
        ('item', 'rho from images more than 5 yr before the pre-event image', '(16) $\\rho$: image > 5 yr before'),
        ('item', 'recovery rate from cells failing in 2009', '(17) Rate: failures of 2009'),
        ('item', 'recovery rate from cells failing in other years', '(18) Rate: other failure years'),
        ('item', 'recovery rate by tree-cover class', '(19) Rate by tree-cover class')]
NR = len(ROWS); RH = 0.215; TOPM, BOTM = 0.10, 0.64; FH8 = TOPM + NR * RH + BOTM; FW8 = FWD
XL0, XP0, GP, RM = 0.04, 1.92, 0.20, 0.08; WP = (FW8 - XP0 - RM - 2 * GP) / 3
fig = plt.figure(figsize=(FW8, FH8)); axs = []
for i in range(3): axs.append(fig.add_axes([(XP0 + i * (WP + GP)) / FW8, BOTM / FH8, WP / FW8, NR * RH / FH8]))
yrow = np.arange(NR)
for ax, key, lab, ci in [(axs[0], 'loss_total', 'Loss 2004–2025\n(Mt CO$_2$)', S['loss_total_ci']), (axs[1], 'gain_total', 'Re-accumulation 2004–2025\n(Mt CO$_2$)', S['gain_total_ci']), (axs[2], 'offset_pct', 'Re-accumulation / loss\n(%)', S['offset_pct_ci'])]:
    c0 = V['central'][key]; vals = [V[k][key] for t, k, _ in ROWS if t == 'item']; xmax = max(vals) / (1 - 0.36 / WP)
    band = ax.axvspan(ci[0], ci[1], color='#E6E6E6', lw=0, zorder=1); band._bg = True; ax.axvline(c0, color=INK, lw=0.6, zorder=2)
    for yv, (t, k, _) in zip(yrow, ROWS):
        if t != 'item': continue
        v = V[k][key]; big_ = k == 'central'
        ax.plot(v, yv, ls='none', marker='o', ms=6 if big_ else 4.5, mfc=INK, mec='white', mew=0.6, zorder=4)
        left = (v < c0 - 1e-9) and (v - 0.36 / WP * xmax > 0)
        ax.annotate(f'{v:.1f}', (v, yv), xytext=(-5 if left else 5, 0), textcoords='offset points', ha='right' if left else 'left', va='center', color=MUTE, zorder=5)
    ax.set_xlim(0, xmax); ax.set_ylim(NR - 0.5, -0.5); ax.set_yticks([]); ax.spines['left'].set_visible(False); ax.set_xlabel(lab)
tr = blended_transform_factory(fig.transFigure, axs[0].transData)
for yv, (t, k, name) in zip(yrow, ROWS):
    fig.text(XL0 / FW8 if t == 'head' else (XL0 + 0.10) / FW8, yv, name, transform=tr, ha='left', va='center', fontweight='bold' if t == 'head' else 'normal')
save(fig, 'Fig8_variants')

# ---------------- supplementary figures ----------------
fig, axs = plt.subplots(1, 2, figsize=(FWD, 2.8), gridspec_kw={'wspace': 0.3, 'left': 0.08, 'right': 0.99}); ys = sorted(float(k) for k in Q['chm_year_share'])
axs[0].bar(ys, [100 * Q['chm_year_share'][str(y)] for y in ys], color='#636363', width=0.75, edgecolor='white', linewidth=0.5); axs[0].set_xlabel('Image year of the canopy height map'); axs[0].set_ylabel('Share of landslide cells (%)'); hgrid(axs[0]); panel(axs[0], 'a', x=-0.17)
ry = Q['ref_height_by_image_year']; axs[1].plot([float(k) for k in ry], list(ry.values()), '-', color=INK, lw=1.1, marker='o', ms=4, mec='white', mew=0.6); axs[1].set_ylim(0, 19); axs[1].set_xlabel('Image year of the canopy height map'); axs[1].set_ylabel('Mean canopy height of\nnever-catalogued forest (m)'); hgrid(axs[1]); panel(axs[1], 'b', x=-0.2)
save(fig, 'FigS1_image_years')
gt = pd.read_csv(D + '/gedi_agbd_by_height_slope_BL.csv'); gsc = pd.read_csv(D + '/gedi_scar_agbd_by_age_slope.csv')
fig, axs = plt.subplots(1, 2, figsize=(FWD, 3.1), gridspec_kw={'wspace': 0.28, 'left': 0.08, 'right': 0.99}); ramp = ['#C7C7C7', '#A0A0A0', '#787878', '#4F4F4F', '#1A1A1A']; sl = ['<10°', '10–20°', '20–30°', '30–40°', '≥40°']
for s_ in range(5):
    d = gt[(gt.sb == s_) & (gt.n >= 100)]; axs[0].plot(d.h, d.agbd, '-', color=ramp[s_], lw=1.2, marker='o', ms=3.6, mec='white', mew=0.5, label=sl[s_])
axs[0].set_xlim(0, 30.5); axs[0].set_ylim(0, 310); axs[0].set_xlabel('CHMv2 mean canopy height at the footprint (m)'); axs[0].set_ylabel('GEDI L4A biomass density (Mg ha$^{-1}$)'); hgrid(axs[0])
axs[0].legend(title='Terrain slope', loc='upper center', bbox_to_anchor=(0.5, -0.2), ncol=3, handlelength=1.4, columnspacing=1.0, borderaxespad=0); panel(axs[0], 'a', x=-0.17)
r3 = ['#BDBDBD', '#737373', '#252525']; s3 = ['<20°', '20–30°', '≥30°']; ab = ['(0, 2]', '(2, 5]', '(5, 10]', '(10, 13]', '(13, 16]', '(16, 22]']; xa = np.arange(6)
for s_ in range(3):
    d = gsc[gsc.s3 == s_].set_index('ab').reindex(ab); axs[1].plot(xa, d.agbd, '-', color=r3[s_], lw=1.2, marker='o', ms=3.8, mec='white', mew=0.5, label=s3[s_])
axs[1].set_xticks(xa); axs[1].set_xticklabels(['0–2', '2–5', '5–10', '10–13', '13–16', '16–22']); axs[1].set_ylim(0, 310); axs[1].set_xlabel('Years since failure at the GEDI shot'); axs[1].set_ylabel('GEDI L4A biomass density on scars (Mg ha$^{-1}$)'); hgrid(axs[1])
axs[1].legend(title='Terrain slope', loc='upper center', bbox_to_anchor=(0.5, -0.2), ncol=3, handlelength=1.4, columnspacing=1.0, borderaxespad=0); panel(axs[1], 'b', x=-0.17)
save(fig, 'FigS3_gedi')
per = pd.read_csv(D + '/persistence_by_failure_year.csv'); M = 100 * per[[str(y) for y in range(2017, 2025)]].values
fig, ax = plt.subplots(figsize=(5.7, 4.6)); im = ax.imshow(M, cmap='Greys', vmin=0, vmax=80, aspect='auto')
ax.set_xticks(range(8)); ax.set_xticklabels(range(2017, 2025)); ax.set_yticks(range(len(per))); ax.set_yticklabels([f"{int(y)}  (n = {int(n):,})".replace(",", " ") for y, n in zip(per['last'], per.n)])
for i in range(M.shape[0]):
    for j in range(M.shape[1]): ax.text(j, i, f'{M[i, j]:.0f}', ha='center', va='center', color='white' if M[i, j] > 45 else INK)
ax.set_xlabel('Year of the official landslide map'); ax.set_ylabel('Year of failure (cells with one catalogued failure)'); cb = fig.colorbar(im, ax=ax, orientation='horizontal', pad=0.16, fraction=0.035, aspect=45); cb.set_label('Cells still mapped as landslide (%)'); cb.outline.set_linewidth(0.5)
for sp in ax.spines.values(): sp.set_visible(False)
save(fig, 'FigS2_persistence_matrix')
ks = P['k_specs']; sp_ = ['elev', 'elev+size', 'elev+image year', 'elev+image year+size', 'elev+failure year', 'elev+failure year+size', 'elev+block+size']; sn = ['Elevation band', '+ size class (central)', '+ image year', '+ image year + size class', '+ failure year', '+ failure year + size class', '+ 10 km block + size class']
fig, ax = plt.subplots(figsize=(6.1, 3.2)); yp = np.arange(len(sp_))[::-1]
for g, dy in zip(GS[:3], (0.18, 0, -0.18)): ax.plot([100 * ks[s_][g] for s_ in sp_], yp + dy, ls='none', marker=MK[g], ms=4.6, mfc=COL[g], mec='white', mew=0.6, label=LAB[g])
ax.set_yticks(yp); ax.set_yticklabels(sn); ax.set_xlim(0, 2.3); ax.set_xlabel('Gain of relative canopy height (% of reference height yr$^{-1}$)'); ax.grid(True, axis='x', color=GRID, lw=0.5); ax.set_axisbelow(True); ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.2), ncol=3, borderaxespad=0)
save(fig, 'FigS4_rate_specifications')
json.dump(ISSUES, open(FIG + '/layout_check_main.json', 'w'), indent=1, ensure_ascii=False)
print('figures written:', sorted(f for f in os.listdir(FIG) if f.endswith('.png')))
