# -*- coding: utf-8 -*-
"""Repeat failures inside 30 m cells, tracked on the 6 m sub-grid.
Each catalogue polygon is rasterised exactly as in q01_catalogue_cells.py (6 m sub-cells of the 30 m grid, centre-in-polygon,
even-odd rule). Here the sub-cells themselves are kept, so that the union over years and the failure history of every
sub-cell are known instead of being approximated from the per-year cell fractions.
Outputs: subcell_patterns.npz  (30 m cell, 22-bit mask of catalogue years 2004-2025, number of 6 m sub-cells with that history)
         subcell_summary.json  (areas per year, union over years, repeat counts)
Usage: python src/checks/subcell_overlap.py <catalogue.gpkg> <output folder>      (output folder: checks/ in the working directory)"""
import sqlite3, struct, json, os, sys, time
import numpy as np, cv2
from matplotlib.path import Path
GPKG, OUT = sys.argv[1], sys.argv[2]
X0, Y1, RES, W, H = 151050.0, 2798910.0, 30.0, 6680, 12558
SUB = 5; RF = RES / SUB; SHIFT = 4; SC = 1 << SHIFT; WS, HS = W * SUB, H * SUB

def parse_gpkg(b):
    flags = b[3]; env = (flags >> 1) & 7
    off = 8 + {0: 0, 1: 32, 2: 48, 3: 48, 4: 64}[env]; polys = []
    def read_geom(o):
        bo = '<' if b[o] == 1 else '>'
        gt = struct.unpack(bo + 'I', b[o+1:o+5])[0]; o += 5
        dim = 2 + (1 if (gt // 1000) in (1, 3) else 0) + (1 if (gt // 1000) in (2, 3) else 0); base = gt % 1000
        if base == 3:
            nr = struct.unpack(bo + 'I', b[o:o+4])[0]; o += 4; rings = []
            for _ in range(nr):
                npt = struct.unpack(bo + 'I', b[o:o+4])[0]; o += 4
                a = np.frombuffer(b, dtype=bo + 'f8', count=npt * dim, offset=o).reshape(npt, dim)[:, :2]
                o += npt * dim * 8; rings.append(a)
            polys.append(rings)
        elif base in (6, 7):
            ng = struct.unpack(bo + 'I', b[o:o+4])[0]; o += 4
            for _ in range(ng): o = read_geom(o)
        else: raise ValueError('geom type %d' % gt)
        return o
    read_geom(off); return polys

t0 = time.time(); con = sqlite3.connect('file:' + GPKG + '?mode=ro', uri=True)
cur = con.execute('select fid, catalog_year, geom from event_catalogs')
keys = []; nbad = 0; nrec = 0; sub_per_rec = 0
for k, (fid, yr, g) in enumerate(cur):
    try: polys = parse_gpkg(g)
    except Exception: nbad += 1; continue
    allpts = np.vstack([r for p in polys for r in p])
    fx0 = int(np.floor((allpts[:, 0].min() - X0) / RF)) - 1; fx1 = int(np.ceil((allpts[:, 0].max() - X0) / RF)) + 1
    fy0 = int(np.floor((Y1 - allpts[:, 1].max()) / RF)) - 1; fy1 = int(np.ceil((Y1 - allpts[:, 1].min()) / RF)) + 1
    w = fx1 - fx0 + 1; h = fy1 - fy0 + 1; m = np.zeros((h, w), np.uint8)
    for rings in polys:
        mm = np.zeros((h, w), np.uint8)
        pts = [np.round((np.stack([(r[:, 0] - X0) / RF - 0.5 - fx0, (Y1 - r[:, 1]) / RF - 0.5 - fy0], 1)) * SC).astype(np.int32) for r in rings]
        cv2.fillPoly(mm, pts, 1, lineType=cv2.LINE_8, shift=SHIFT)
        yy, xx = np.nonzero(mm)
        if len(yy) == 0: continue
        verts = []; codes = []
        for r in rings: verts.append(r); codes += [Path.MOVETO] + [Path.LINETO] * (len(r) - 2) + [Path.CLOSEPOLY]
        path = Path(np.vstack(verts), codes)
        ins = path.contains_points(np.stack([X0 + (xx + fx0 + 0.5) * RF, Y1 - (yy + fy0 + 0.5) * RF], 1))
        m[yy[ins], xx[ins]] = 1
    ys, xs = np.nonzero(m); nrec += 1
    if len(ys) == 0: continue
    gy = ys + fy0; gx = xs + fx0; ok = (gy >= 0) & (gy < HS) & (gx >= 0) & (gx < WS)
    keys.append((gy[ok].astype(np.int64) * WS + gx[ok]) * 32 + (int(yr) - 2004)); sub_per_rec += int(ok.sum())
    if k % 5000 == 0: print(k, round(time.time() - t0, 1), flush=True)
print('rasterised', nrec, 'bad', nbad, 'sub-cells (with repeats)', sub_per_rec, round(time.time() - t0, 1), flush=True)
key = np.unique(np.concatenate(keys)); del keys                      # one entry per (sub-cell, catalogue year)
sub = key >> 5; yr = (key & 31).astype(np.int64)
per_year = np.bincount(yr, minlength=22)
start = np.flatnonzero(np.r_[True, sub[1:] != sub[:-1]]); usub = sub[start]
mask = np.bitwise_or.reduceat(np.left_shift(1, yr), start).astype(np.int64); nyr = np.add.reduceat(np.ones(len(sub), np.int64), start)
cell = (usub // WS // SUB) * W + (usub % WS) // SUB
k2, cnt = np.unique(cell * (1 << 22) + mask, return_counts=True)
pc = (k2 >> 22).astype(np.int32); pm = (k2 & ((1 << 22) - 1)).astype(np.int32)
ha = RF * RF / 1e4
S = {'records': int(nrec), 'bad_geometries': int(nbad), 'sum_of_polygons_ha': float(sub_per_rec * ha),
     'sum_of_years_ha (overlaps within a year removed)': float(len(key) * ha), 'union_over_years_ha': float(len(usub) * ha),
     'area_by_year_ha': {str(2004 + i): float(per_year[i] * ha) for i in range(22)},
     'subcells_by_number_of_years': {str(int(n)): int(c) for n, c in zip(*np.unique(nyr, return_counts=True))},
     'area_failed_in_2plus_years_ha': float((nyr >= 2).sum() * ha), 'cells_30m': int(len(np.unique(pc))), 'pattern_rows': int(len(pc)), 'seconds': round(time.time() - t0, 1)}
os.makedirs(OUT, exist_ok=True)
np.savez_compressed(OUT + '/subcell_patterns.npz', cell=pc, mask=pm, count=cnt.astype(np.uint8))
json.dump(S, open(OUT + '/subcell_summary.json', 'w'), indent=1); print(json.dumps(S, indent=1)); print('DONE', flush=True)
