# -*- coding: utf-8 -*-
"""Automated layout checks for matplotlib figures: every drawn text >= MINPT points; no two texts overlap; no text or legend
covers data marks (lines, markers, error bars, bars) of any axes; arrows of schematic figures do not run through text.
Texts meant to sit on marks (e.g. counts inside bars) carry the attribute _overlay = True and are skipped in the mark check."""
import numpy as np
from matplotlib.text import Text
from matplotlib.collections import PathCollection, LineCollection, PolyCollection
from matplotlib.patches import Rectangle, FancyArrowPatch
from matplotlib.image import AxesImage
from matplotlib.legend import Legend

MINPT = 8.0
NONE = (None, 'None', 'none', '', ' ')


def _drawn_ticklabels(fig):
    alltl, drawn = set(), set()
    for ax in fig.axes:
        for axis in (ax.xaxis, ax.yaxis):
            for tk in axis.get_major_ticks() + axis.get_minor_ticks():
                alltl.update([tk.label1, tk.label2])
            try:
                ticks = axis._update_ticks()
            except Exception:
                ticks = axis.get_major_ticks()
            for tk in ticks:
                for lb in (tk.label1, tk.label2):
                    if lb.get_visible() and lb.get_text().strip(): drawn.add(lb)
    return alltl, drawn


def texts(fig, r):
    alltl, drawn = _drawn_ticklabels(fig)
    out = []
    for t in fig.findobj(Text):
        if not t.get_visible() or not t.get_text().strip(): continue
        if t in alltl and t not in drawn: continue
        a = t.axes
        if a is not None and not a.get_visible(): continue
        bb = t.get_window_extent(r)
        if bb.width < 0.5 or bb.height < 0.5: continue
        out.append((t, bb))
    return out


def _dense(xy, step=1.0):
    xy = np.asarray(xy, float); xy = xy[np.all(np.isfinite(xy), 1)]
    if len(xy) < 2: return xy
    out = [xy[:1]]
    for a, b in zip(xy[:-1], xy[1:]):
        n = max(int(np.hypot(*(b - a)) / step), 1); out.append(a + (b - a) * np.linspace(0, 1, n + 1)[1:, None])
    return np.vstack(out)


def marks(fig, r):
    """Data marks of every non-image axes in display pixels: ('pts', array, radius_px, label) or ('box', Bbox, label)."""
    px = fig.dpi / 72.0; M = []
    for ax in fig.axes:
        if not ax.get_visible() or any(isinstance(c, AxesImage) for c in ax.get_children()): continue
        for ln in ax.lines:
            if not ln.get_visible(): continue
            xy = ln.get_transform().transform(np.asarray(ln.get_xydata(), float))
            lab = f'line {ln.get_label()}'
            if ln.get_linestyle() not in NONE and len(xy) > 1: M.append(('pts', _dense(xy), 0.5 * ln.get_linewidth() * px, lab))
            if ln.get_marker() not in NONE: M.append(('pts', xy[np.all(np.isfinite(xy), 1)], 0.5 * ln.get_markersize() * px, lab + ' marker'))
        for c in ax.collections:
            if not c.get_visible(): continue
            if isinstance(c, PathCollection):
                off = c.get_offset_transform().transform(c.get_offsets()); s = np.asarray(c.get_sizes()) if len(c.get_sizes()) else np.array([36.0])
                M.append(('pts', off, 0.5 * np.sqrt(s.max()) * px, 'scatter'))
            elif isinstance(c, LineCollection):
                tr = c.get_transform()
                for seg in c.get_segments():
                    if len(seg) > 1: M.append(('pts', _dense(tr.transform(seg)), 0.5 * max(np.max(c.get_linewidths()), 0.5) * px, 'error bar or segment'))
        for p in ax.patches:
            if isinstance(p, Rectangle) and p.get_visible() and p.get_width() != 0 and p.get_height() != 0 and not getattr(p, '_bg', False):
                M.append(('box', p.get_window_extent(r), 'bar'))
    return M


def _hit(bb, m, pad=0.0):
    x0, y0, x1, y1 = bb.x0 + pad, bb.y0 + pad, bb.x1 - pad, bb.y1 - pad
    if m[0] == 'box':
        b = m[1]; return min(x1, b.x1) - max(x0, b.x0) > 0.5 and min(y1, b.y1) - max(y0, b.y0) > 0.5
    p, rad = m[1], m[2]
    if len(p) == 0: return False
    dx = np.maximum(np.maximum(x0 - p[:, 0], p[:, 0] - x1), 0); dy = np.maximum(np.maximum(y0 - p[:, 1], p[:, 1] - y1), 0)
    return bool(np.any(np.hypot(dx, dy) < rad))


def thin_lines(fig, minlw=0.5):
    """visible strokes thinner than minlw points (BMC: lines at least 0.5 pt at the printed width)"""
    from matplotlib.lines import Line2D
    from matplotlib.collections import Collection
    from matplotlib.patches import Patch
    from matplotlib.colors import to_rgba_array
    out = []
    for l in fig.findobj(Line2D):
        if not l.get_visible() or (l.axes is not None and not l.axes.get_visible()): continue
        if l.get_linestyle() not in NONE and 0 < l.get_linewidth() < minlw - 1e-9 and len(l.get_xydata()) > 1: out.append(f'thin line {l.get_linewidth():.2f} pt: {l.get_label()}')
        if l.get_marker() not in NONE and 0 < l.get_markeredgewidth() < minlw - 1e-9 and str(l.get_markeredgecolor()) not in ('none', 'None'): out.append(f'thin marker edge {l.get_markeredgewidth():.2f} pt: {l.get_label()}')
    for c in fig.findobj(Collection):
        if not c.get_visible() or not len(c.get_paths()): continue
        lw = np.atleast_1d(c.get_linewidths()); ec = to_rgba_array(c.get_edgecolors()) if len(c.get_edgecolors()) else np.zeros((0, 4))
        if len(ec) and ec[:, 3].max() > 0 and np.any((lw > 0) & (lw < minlw - 1e-9)): out.append(f'thin collection edge {lw.min():.2f} pt: {type(c).__name__}')
    for p in fig.findobj(Patch):
        if not p.get_visible() or p is fig.patch: continue
        if 0 < p.get_linewidth() < minlw - 1e-9 and p.get_edgecolor()[3] > 0: out.append(f'thin patch edge {p.get_linewidth():.2f} pt: {type(p).__name__}')
    return sorted(set(out))


def check(fig, name, arrows=False, minpt=MINPT, verbose=True):
    fig.canvas.draw(); r = fig.canvas.get_renderer(); T = texts(fig, r); issues = thin_lines(fig)
    for t, bb in T:
        if t.get_fontsize() < minpt - 1e-6: issues.append(f'small text {t.get_fontsize():.1f} pt: {t.get_text()[:50]!r}')
    pt = fig.dpi / 72.0
    for i in range(len(T)):
        for j in range(i + 1, len(T)):
            a, b = T[i][1], T[j][1]
            if min(a.x1, b.x1) - max(a.x0, b.x0) > 0.6 * pt and min(a.y1, b.y1) - max(a.y0, b.y0) > 0.6 * pt:
                issues.append(f'text overlap: {T[i][0].get_text()[:40]!r} / {T[j][0].get_text()[:40]!r}')
    M = marks(fig, r)
    legs = [l for l in fig.findobj(Legend) if l.get_visible()]
    for t, bb in T:
        if getattr(t, '_overlay', False) or any(t in l.get_texts() or t is l.get_title() for l in legs): continue
        for m in M:
            if _hit(bb, m, pad=0.4 * pt): issues.append(f'text on data: {t.get_text()[:40]!r} -> {m[-1]}'); break
    for l in legs:
        bb = l.get_window_extent(r)
        for m in M:
            if _hit(bb, m, pad=1.0 * pt): issues.append(f'legend on data: {[x.get_text()[:18] for x in l.get_texts()][:2]} -> {m[-1]}'); break
    if arrows:
        for ax in fig.axes:
            for p in ax.patches:
                if not isinstance(p, FancyArrowPatch): continue
                paths, _ = p._get_path_in_displaycoord()
                for pth in (paths if isinstance(paths, list) else [paths]):
                    for poly in pth.to_polygons(closed_only=False):
                        P = _dense(poly)
                        for t, bb in T:
                            if _hit(bb, ('pts', P, 0.4 * pt, 'arrow'), pad=0.2 * pt): issues.append(f'arrow through text: {t.get_text()[:40]!r}')
    issues = list(dict.fromkeys(issues))
    if verbose: print(f'[{name}] {len(T)} texts, {len(M)} mark groups: ' + ('OK' if not issues else f'{len(issues)} issue(s)'), *[' - ' + s for s in issues], sep='\n')
    return issues
