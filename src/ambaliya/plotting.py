"""Shared figure style: one palette, thin marks, recessive axes (validated for colour vision
deficiency with the dataviz palette validator on 15 Nov 2026)."""

from __future__ import annotations

SERIES = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100"]  # blue, orange, aqua, yellow (in order)
INK = "#0b0b0b"
INK_2 = "#52514e"
MUTED = "#898781"
GRID = "#e1e0d9"
SURFACE = "#fcfcfb"
LIGHT_WATER = "#cde2fb"  # step 100 of the blue ramp: permanent water, recessive
HIT, FALSE_ALARM, MISS = SERIES[0], SERIES[1], SERIES[2]


def setup():
    import matplotlib as mpl

    mpl.use("Agg")
    mpl.rcParams.update(
        {
            "figure.facecolor": SURFACE,
            "axes.facecolor": SURFACE,
            "savefig.facecolor": SURFACE,
            "axes.edgecolor": "#c3c2b7",
            "axes.labelcolor": INK_2,
            "xtick.color": MUTED,
            "ytick.color": MUTED,
            "text.color": INK,
            "axes.titlecolor": INK,
            "axes.grid": True,
            "grid.color": GRID,
            "grid.linewidth": 0.6,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.prop_cycle": mpl.cycler(color=SERIES),
            "lines.linewidth": 1.8,
            "font.family": "sans-serif",
            "font.sans-serif": ["Segoe UI", "DejaVu Sans", "Arial"],
            "font.size": 10,
            "axes.titlesize": 11,
            "axes.titleweight": "semibold",
            "legend.frameon": False,
            "savefig.dpi": 150,
            "savefig.bbox": "tight",
        }
    )


def category_cmap():
    """Colours for metrics.category_map: excluded (NaN), correct negative, hit, miss, false alarm."""
    from matplotlib.colors import ListedColormap

    return ListedColormap([SURFACE, HIT, MISS, FALSE_ALARM])
