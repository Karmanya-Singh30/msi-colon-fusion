"""Helpers for tile-level attribution overlays on a patient canvas (Phase 9). Pure numpy/matplotlib; no training code."""
import re
from collections import Counter

import numpy as np

CAPTION = "Model view, not a diagnosis. Attribution is not shown to be explanatory."
_COORD = re.compile(r"_\((\d+),(\d+)\)\.jpg$")


def parse_coords(name):
    """Tile filename '..._(x,y).jpg' -> (x, y) level-0 pixel ints. Raises ValueError if the pattern is absent."""
    m = _COORD.search(str(name))
    if not m:
        raise ValueError(f"no _(x,y).jpg coordinate in {name!r}")
    return int(m.group(1)), int(m.group(2))


def slide_id(name):
    return str(name).rsplit("_(", 1)[0]


def tile_pitch(coords_list):
    """Modal positive coordinate step (x and y, per slide) over many [n,2] arrays = the sampling grid pitch in level-0 px."""
    c = Counter()
    for co in coords_list:
        for ax in (0, 1):
            u = np.unique(co[:, ax])
            c.update(np.diff(u).tolist())
    c.pop(0, None)
    return int(c.most_common(1)[0][0])


def tile_rects(coords, size, scale=1.0):
    """Squares [n,4] (x0,y0,x1,y1) of side size*scale centred on the true tile centre (coords are top-left, footprint `size`)."""
    co = np.asarray(coords, float)
    cx, cy = co[:, 0] + size / 2, co[:, 1] + size / 2
    h = size * scale / 2
    return np.stack([cx - h, cy - h, cx + h, cy + h], 1)


def canvas_extent(rects, pad=0.5):
    """(xmin, xmax, ymin, ymax) enclosing all rects with `pad` tile-widths of margin."""
    w = float((rects[:, 2] - rects[:, 0]).max()) * pad
    return rects[:, 0].min() - w, rects[:, 2].max() + w, rects[:, 1].min() - w, rects[:, 3].max() + w


def sym_vmax(*arrays):
    """Symmetric colour limit: max |value| over all arrays (1.0 if all zero), so 0 is always the colormap centre."""
    v = max(float(np.nanmax(np.abs(a))) for a in arrays if np.size(a))
    return v if v > 0 else 1.0


def fold_of(split, pid, repeat):
    """The single fold in `repeat` whose TEST set holds pid; asserts pid is never in that fold's training set."""
    d = split[split.repeat == repeat]
    t = d[(d.patient_id == pid) & (d.role == "test")]
    if len(t) != 1:
        raise ValueError(f"{pid} is test in {len(t)} folds of repeat {repeat}, expected 1")
    f = t.fold.iloc[0]
    if ((d.fold == f) & (d.role == "train") & (d.patient_id == pid)).any():
        raise AssertionError(f"{pid} is in the training set of its own explaining fold")
    return int(f)


def draw_canvas(ax, coords, vals, vmax, size, imgs=None, scale=3.0, cmap="RdBu_r", lw=2.2):
    """Place each tile at its (x,y) on the canvas; border (and a light tint) coloured by signed value on a symmetric scale.
    Tiles are drawn at `scale` x their true footprint (display only). y axis inverted (slide convention). Returns the mappable."""
    import matplotlib.pyplot as plt
    from matplotlib.colors import Normalize
    from matplotlib.patches import Rectangle
    norm, cm = Normalize(-vmax, vmax), plt.get_cmap(cmap)
    r = tile_rects(coords, size, scale)
    for k, (x0, y0, x1, y1) in enumerate(r):
        if imgs is not None:
            ax.imshow(imgs[k], extent=(x0, x1, y1, y0), zorder=2, interpolation="nearest")
        ax.add_patch(Rectangle((x0, y0), x1 - x0, y1 - y0, fill=imgs is None, fc=cm(norm(vals[k])), ec=cm(norm(vals[k])),
                               lw=lw, alpha=1.0 if imgs is None else 1.0, zorder=3))
        if imgs is not None:
            ax.add_patch(Rectangle((x0, y0), x1 - x0, y1 - y0, fc=cm(norm(vals[k])), ec="none", alpha=0.22, zorder=3))
    x0, x1, y0, y1 = canvas_extent(r)
    ax.set_xlim(x0, x1); ax.set_ylim(y1, y0); ax.set_aspect("equal"); ax.tick_params(labelsize=5)
    return plt.cm.ScalarMappable(norm=norm, cmap=cm)
