"""A small flood that runs anywhere in seconds, with no data: a dam break into a dry valley.

Used by ``ambaliya demo`` and ``examples/quickstart.py``. A reservoir at the west end of a valley
is released at t = 0; the water runs east down the valley floor, round a hill and up its sides.
The walls are closed, so the total volume must stay constant to round-off: a check anyone can
see.
"""

from __future__ import annotations

import time

import numpy as np


def valley(nx: int = 240, ny: int = 120, dx: float = 5.0, level: float = 9.0):
    """Bed elevation ``z`` and initial depth ``h`` (m) for the demo, on an ny x nx grid.

    The valley floor falls 4 m per km to the east and rises 2 m to each side; a 1.5 m hill
    stands in the way; the reservoir fills the western 15 % up to ``level``.
    """
    x = (np.arange(nx) + 0.5) * dx
    y = (np.arange(ny) + 0.5) * dx
    X, Y = np.meshgrid(x, y)
    length, width = nx * dx, ny * dx
    z = 0.004 * (length - X) + 2.0 * ((Y - width / 2) / (width / 2)) ** 2
    z += 1.5 * np.exp(-(((X - 0.55 * length) / 60.0) ** 2 + ((Y - 0.4 * width) / 50.0) ** 2))
    h = np.where(X < 0.15 * length, np.maximum(0.0, level - z), 0.0)
    return z, h


def run(times=(20.0, 60.0, 120.0), nx=240, ny=120, dx=5.0, n=0.035, use_core=None):
    """Run the demo; return the bed, the depth at each time, the volume drift and the timing.

    ``use_core``: True for the C++ solver, False for the Python reference, None for C++ when
    it is built.
    """
    from ambaliya import core
    from ambaliya.solver2d import Solver2D

    if use_core is None:
        use_core = core.available()
    z, h = valley(nx, ny, dx)
    cls = core.CoreSolver2D if use_core else Solver2D
    s = cls(z, h, dx=dx, n=n)
    v0 = s.volume()
    snapshots = {}
    t0 = time.perf_counter()
    for t in times:
        s.run(t)
        snapshots[t] = s.h.copy()
    wall = time.perf_counter() - t0
    return {
        "z": z,
        "depths": snapshots,
        "relative_volume_change": abs(s.volume() - v0) / v0,
        "steps": s.steps,
        "seconds": wall,
        "solver": "C++/OpenMP" if use_core else "Python (NumPy)",
        "dx": dx,
    }


def figure(result: dict, path) -> None:
    """Depth maps at each time over the terrain, in the project's style."""
    from matplotlib.colors import LinearSegmentedColormap

    from ambaliya import plotting

    plotting.setup()
    import matplotlib.pyplot as plt

    z, depths, dx = result["z"], result["depths"], result["dx"]
    ny, nx = z.shape
    extent = (0, nx * dx, 0, ny * dx)
    ramp = ["#cde2fb", "#86b6ef", "#3987e5", "#1c5cab", "#0d366b"]  # blue 100-700
    cmap = LinearSegmentedColormap.from_list("depth", ramp)
    vmax = max(float(np.max(h)) for h in depths.values())
    fig, axes = plt.subplots(len(depths), 1, figsize=(8, 2.2 * len(depths) + 0.8), sharex=True)
    for ax, (t, h) in zip(np.atleast_1d(axes), depths.items(), strict=True):
        ax.contour(
            z, levels=12, colors=plotting.GRID, linewidths=0.6, extent=extent, origin="lower"
        )
        wet = np.where(h > 0.01, h, np.nan)
        im = ax.imshow(
            wet,
            extent=extent,
            origin="lower",
            cmap=cmap,
            vmin=0,
            vmax=vmax,
            interpolation="nearest",
        )
        ax.set_title(f"t = {t:g} s", fontsize=9, loc="left")
        ax.set_ylabel("y (m)")
        ax.grid(False)
    np.atleast_1d(axes)[-1].set_xlabel("x (m)")
    fig.colorbar(im, ax=axes, label="water depth (m)", shrink=0.8)
    drift = result["relative_volume_change"]
    fig.suptitle(
        f"Dam break into a dry valley ({result['solver']}, {result['steps']} steps in "
        f"{result['seconds']:.1f} s; volume change {0 if drift == 0 else f'{drift:.0e}'})",
        fontsize=9,
    )
    fig.savefig(path)
    plt.close(fig)
