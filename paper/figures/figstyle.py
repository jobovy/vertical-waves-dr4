"""Matplotlib style for the paper's figures.

Figures are made at the size at which they are included (AASTeX two-column:
column width 3.4 in, text width 7.0 in), with axis labels at the paper's text
size (10 pt) and tick labels and legends at 9 pt, and saved as PDF with
TrueType fonts. The colours are the Wong (2011) colour-blind-safe palette.
"""
import matplotlib as mpl
import numpy

ONE_COLUMN = 3.4
TWO_COLUMN = 7.0
FS = dict(label=10, tick=9, legend=9, note=9)

BLUE, VERMILLION, GREEN, PURPLE, ORANGE, SKY, YELLOW, BLACK = (
    "#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#F0E442", "#000000")
DR2 = "0.45"  # Gaia DR2 (BB19) points
DR4 = VERMILLION  # the DR4 baseline
DR4BB19 = BLUE  # DR4 data with the BB19 selection


def apply():
    mpl.rcParams.update({
        "figure.dpi": 150,
        "savefig.dpi": 300,
        "font.size": FS["label"],
        "axes.labelsize": FS["label"],
        "axes.titlesize": FS["label"],
        "legend.fontsize": FS["legend"],
        "xtick.labelsize": FS["tick"],
        "ytick.labelsize": FS["tick"],
        "xtick.direction": "in",
        "ytick.direction": "in",
        "xtick.top": True,
        "ytick.right": True,
        "legend.frameon": False,
        "legend.handlelength": 1.6,
        "legend.borderaxespad": 0.4,
        "lines.linewidth": 1.4,
        "lines.markersize": 4,
        "errorbar.capsize": 0,
        "axes.linewidth": 0.8,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "mathtext.fontset": "dejavusans",
    })


def audit(fig, name):
    """Check that every legend and every text placed inside an axes lies inside
    its frame and does not cover a plotted line, marker, or error bar. Returns
    the number of problems and prints them."""
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    bad = []
    pad = 1.0 * fig.dpi / 72.0
    for k, ax in enumerate(fig.axes):
        ab = ax.get_window_extent(r)
        boxes = [("legend", lg.get_window_extent(r)) for lg in ax.get_children()
                 if isinstance(lg, mpl.legend.Legend)]
        boxes += [("text %r" % t.get_text()[:20], t.get_window_extent(r)) for t in ax.texts
                  if t.get_visible() and t.get_text().strip()]
        pts = []
        for ln in ax.lines:
            if not ln.get_visible():
                continue
            xy = ln.get_xydata()
            xy = xy[numpy.all(numpy.isfinite(xy), axis=1)]
            if len(xy) == 0:
                continue
            P = ln.get_transform().transform(xy)
            if len(P) > 1 and ln.get_linestyle() not in ("None", "", " "):
                t = numpy.linspace(0.0, 1.0, 20)[None, :, None]
                P = numpy.concatenate([P, (P[:-1, None, :] * (1 - t) + P[1:, None, :] * t).reshape(-1, 2)])
            pts.append(P)
        for c in ax.collections:
            try:
                paths = c.get_paths()
            except Exception:
                continue
            if isinstance(c, (mpl.collections.LineCollection, mpl.collections.PolyCollection)):
                for p in paths:
                    v = c.get_transform().transform(p.vertices)
                    if len(v) > 1:
                        t = numpy.linspace(0.0, 1.0, 20)[None, :, None]
                        pts.append(numpy.concatenate([v, (v[:-1, None, :] * (1 - t) + v[1:, None, :] * t).reshape(-1, 2)]))
            elif isinstance(c, mpl.collections.PathCollection):
                off = c.get_offsets()
                if len(off):
                    pts.append(c.get_offset_transform().transform(off))
        P = numpy.concatenate(pts) if pts else numpy.zeros((0, 2))
        for what, bb in boxes:
            cx, cy = 0.5 * (bb.x0 + bb.x1), 0.5 * (bb.y0 + bb.y1)
            if not (ab.x0 <= cx <= ab.x1 and ab.y0 <= cy <= ab.y1):
                continue  # placed outside the axes on purpose
            out = max(ab.x0 - bb.x0, bb.x1 - ab.x1, ab.y0 - bb.y0, bb.y1 - ab.y1)
            if out > 0.5:
                bad.append(f"{name}: axes {k} {what} crosses the frame by {out:.1f} px")
            m = (P[:, 0] > bb.x0 - pad) & (P[:, 0] < bb.x1 + pad) & (P[:, 1] > bb.y0 - pad) & (P[:, 1] < bb.y1 + pad)
            if m.any():
                bad.append(f"{name}: axes {k} {what} covers {m.sum()} plotted point(s)")
    for b in bad:
        print("  AUDIT", b)
    return len(bad)
