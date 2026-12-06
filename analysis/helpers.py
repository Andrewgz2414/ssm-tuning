"""Shared helpers for publication figures. Pair with paper.mplstyle.

Copy this file and paper.mplstyle next to the figure scripts, then:

    import matplotlib.pyplot as plt
    plt.style.use(Path(__file__).with_name("paper.mplstyle"))
    from helpers import (panel_label, shared_legend, diverging_norm, discrete_norm,
                         entity_colors, background_lines, ref_line, save_figure,
                         map_axes, decorate_map, stipple, region_box, layout_check)

cartopy is imported lazily, so non-map figures do not need it.
"""

from pathlib import Path

import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import matplotlib.transforms as mtransforms
import numpy as np
from matplotlib.patches import Patch, Rectangle

SINGLE_COL = 3.5   # inches
DOUBLE_COL = 7.2

# Okabe-Ito, colourblind-safe. Order matters only for entity_colors().
OKABE_ITO = ["#0072B2", "#D55E00", "#009E73", "#CC79A7",
             "#E69F00", "#56B4E9", "#F0E442", "#000000"]


# ----------------------------------------------------------------- colour
def entity_colors(names, palette=None):
    """Fixed name -> colour mapping. Define it ONCE per project (e.g. in a
    config module) and import it in every figure so an entity never changes
    colour. Falls back to tab20 when there are more names than palette colours."""
    palette = list(palette or OKABE_ITO)
    if len(names) > len(palette):
        palette = [mcolors.to_hex(c) for c in plt.get_cmap("tab20").colors]
    if len(names) > len(palette):
        raise ValueError(f"{len(names)} entities > {len(palette)} colours; pass a palette")
    return dict(zip(names, palette))


def discrete_norm(vmin, vmax, step, cmap="viridis", extend="both"):
    """Discrete levels for gridded fields. Returns (levels, norm, cmap, extend)."""
    levels = np.arange(vmin, vmax + step * 0.5, step)
    cmap = plt.get_cmap(cmap)
    norm = mcolors.BoundaryNorm(levels, ncolors=cmap.N, extend=extend)
    return levels, norm, cmap, extend


def diverging_norm(vmax, step, cmap="RdBu_r", extend="both"):
    """Discrete levels symmetric about zero for anomalies / differences.
    Returns (levels, norm, cmap, extend)."""
    return discrete_norm(-abs(vmax), abs(vmax), step, cmap=cmap, extend=extend)


# ----------------------------------------------------------------- panels
def panel_label(ax, label, x_pt=-4, y_pt=4, **kw):
    """Bold 9 pt '(a)' at the top-left corner of an axes, nudged outward by
    (x_pt, y_pt) points so it never sits on data."""
    fig = ax.figure
    offset = mtransforms.ScaledTranslation(x_pt / 72, y_pt / 72, fig.dpi_scale_trans)
    kw = {"fontsize": 9, "fontweight": "bold", "ha": "right", "va": "bottom", **kw}
    return ax.text(0, 1, label, transform=ax.transAxes + offset, **kw)


def shared_legend(fig, axes=None, extra=(), loc="lower center", bbox_to_anchor=None,
                  ncol=None, **kw):
    """One legend for the whole figure, de-duplicated by label across axes.
    extra = additional handles (e.g. the proxy returned by stipple()).
    By default it sits centred directly above the topmost panel content
    (titles and panel labels included); pass loc='upper center',
    bbox_to_anchor=(0.5, 0.0) to put it underneath. Call it after all titles,
    labels and colourbars exist."""
    handles, labels = [], []
    for ax in (axes if axes is not None else fig.axes):
        for h, lab in zip(*ax.get_legend_handles_labels()):
            if lab not in labels and not lab.startswith("_"):
                handles.append(h)
                labels.append(lab)
    for h in extra:
        if h.get_label() not in labels:
            handles.append(h)
            labels.append(h.get_label())
    if bbox_to_anchor is None:
        fig.canvas.draw()
        r = fig.canvas.get_renderer()
        boxes = [a.get_tightbbox(r) for a in fig.axes if a.get_visible()]
        top = max(b.y1 for b in boxes if b is not None) / fig.bbox.height
        bbox_to_anchor = (0.5, top)
    ncol = ncol or min(len(labels), 4)
    return fig.legend(handles, labels, loc=loc, bbox_to_anchor=bbox_to_anchor,
                      ncol=ncol, frameon=False, **kw)


def background_lines(ax, x, Y, color="0.5", lw=0.3, alpha=0.25, **kw):
    """Dense context (ensemble members, raw samples): thin and translucent.
    Y has shape (n_lines, len(x)). Unlabelled, so it stays out of legends."""
    return ax.plot(x, np.asarray(Y).T, color=color, lw=lw, alpha=alpha, **kw)


def ref_line(ax, value, axis="y", **kw):
    """Dashed reference line (expected value, zero, threshold)."""
    kw = {"color": "0.3", "lw": 0.8, "ls": "--", "zorder": 0.5, **kw}
    return ax.axhline(value, **kw) if axis == "y" else ax.axvline(value, **kw)


# ----------------------------------------------------------------- maps
def map_axes(fig, spec, projection="robinson", central_longitude=0):
    """Add a cartopy GeoAxes in a GridSpec slot. projection: 'robinson',
    'platecarree', or any cartopy CRS instance."""
    import cartopy.crs as ccrs
    if isinstance(projection, str):
        projection = {"robinson": ccrs.Robinson, "platecarree": ccrs.PlateCarree}[
            projection.lower()](central_longitude=central_longitude)
    return fig.add_subplot(spec, projection=projection)


def decorate_map(ax, extent=None, gridlines=True, labels=False, step=(30, 30)):
    """Coastlines 0.5 pt black, faint dotted graticule (alpha 0.3).
    extent = (lon0, lon1, lat0, lat1) in PlateCarree degrees."""
    import cartopy.crs as ccrs
    import matplotlib.ticker as mticker
    if extent is not None:
        ax.set_extent(extent, crs=ccrs.PlateCarree())
    ax.coastlines(linewidth=0.5, color="black")
    if gridlines:
        gl = ax.gridlines(crs=ccrs.PlateCarree(), linewidth=0.4, color="0.4",
                          alpha=0.3, linestyle=":", draw_labels=labels)
        gl.xlocator = mticker.MultipleLocator(step[0])
        gl.ylocator = mticker.MultipleLocator(step[1])
        if labels:
            gl.top_labels = gl.right_labels = False
            gl.xlabel_style = gl.ylabel_style = {"size": 7}
        return gl
    return None


def stipple(ax, lon, lat, mask, hatch="....", label="p < 0.05", transform=None):
    """Hatch where mask is True (significance / robustness). Returns a legend
    proxy so the stippling is explained in the legend."""
    if transform is None and hasattr(ax, "projection"):
        import cartopy.crs as ccrs
        transform = ccrs.PlateCarree()
    kw = {"transform": transform} if transform is not None else {}
    ax.contourf(lon, lat, np.asarray(mask, dtype=float), levels=[0.5, 1.5],
                colors="none", hatches=[hatch], **kw)
    return Patch(facecolor="none", edgecolor="0.2", hatch=hatch, linewidth=0, label=label)


def region_box(ax, lon0, lon1, lat0, lat1, color="#D55E00", lw=1.0, **kw):
    """Thin outline of a region of interest a later panel zooms into.
    On maps the edges are densified so they follow the projection
    (a plain Rectangle would be skewed on Robinson)."""
    if hasattr(ax, "projection"):
        import cartopy.crs as ccrs
        n = 100
        lons = np.concatenate([np.linspace(lon0, lon1, n), np.full(n, lon1),
                               np.linspace(lon1, lon0, n), np.full(n, lon0)])
        lats = np.concatenate([np.full(n, lat0), np.linspace(lat0, lat1, n),
                               np.full(n, lat1), np.linspace(lat1, lat0, n)])
        return ax.plot(lons, lats, color=color, lw=lw,
                       transform=kw.pop("transform", ccrs.PlateCarree()), **kw)[0]
    return ax.add_patch(Rectangle((lon0, lat0), lon1 - lon0, lat1 - lat0,
                                  fill=False, edgecolor=color, linewidth=lw, **kw))


# ----------------------------------------------------------------- output
def save_figure(fig, stem, dpi=300):
    """Save <stem>.pdf (vector) and <stem>.png (300 dpi), tight bbox.
    Returns the PNG path - open it and review it before calling the figure done."""
    stem = Path(stem)
    stem.parent.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(stem.with_suffix(f".{ext}"), dpi=dpi, bbox_inches="tight")
    return stem.with_suffix(".png")


def layout_check(fig):
    """Automatic pre-review: returns overlapping pairs among the drawn text
    (titles, axis/tick/colourbar labels, panel labels, annotations) and legends.
    Only tick labels actually drawn (inside the view limits) are considered.
    Clipping at the figure edge is not checked: save_figure() uses a tight bbox.
    It does not replace opening the PNG and looking at it."""
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    items, tick_ids, legend_text_ids = [], set(), set()
    for ax in fig.axes:
        for axis in (ax.xaxis, ax.yaxis):
            lo, hi = sorted(axis.get_view_interval())
            for tick in axis.get_major_ticks() + axis.get_minor_ticks():
                for lab in (tick.label1, tick.label2):
                    tick_ids.add(id(lab))
                    if lab.get_visible() and lab.get_text().strip() and \
                       lo - 1e-9 <= tick.get_loc() <= hi + 1e-9:
                        items.append((lab.get_text(), lab.get_window_extent(renderer)))
    for leg in fig.findobj(plt.matplotlib.legend.Legend):
        legend_text_ids.update(id(t) for t in leg.findobj(plt.Text))
        items.append(("<legend>", leg.get_window_extent(renderer)))
    for t in fig.findobj(plt.Text):
        if id(t) in tick_ids or id(t) in legend_text_ids:
            continue
        if t.get_visible() and t.get_text().strip():
            items.append((t.get_text().strip()[:40], t.get_window_extent(renderer)))
    problems = []
    for i in range(len(items)):
        for j in range(i + 1, len(items)):
            (n1, b1), (n2, b2) = items[i], items[j]
            if b1.width > 0 and b2.width > 0 and b1.overlaps(b2):
                problems.append(f"overlap: {n1!r} / {n2!r}")
    return problems
