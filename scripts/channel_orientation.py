"""Experiment: how much water can a river channel carry on a square grid, aligned vs diagonal?

A straight channel, 1 km wide, with banks well above the water, slope S and Manning's n,
carrying a discharge Q. At steady state the exact depth is Manning's normal depth

    h_n = (n Q / (W sqrt(S)))^(3/5).

We build the same channel aligned with the grid and at 45 degrees, at several cell sizes,
run to steady state with the C++ core, and compare the depth mid-channel with h_n. A larger
depth means the grid adds resistance (a narrower effective channel, or numerical losses).

    .venv/Scripts/python scripts/channel_orientation.py
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np

from ambaliya import core
from ambaliya.boundaries import Boundaries2D, Discharge, NormalDepth, Segment

W, S, N_CH, Q, BANK = 1000.0, 1.5e-4, 0.03, 20000.0, 25.0
LENGTH = 24000.0  # along the channel (m)


def run_case(dx: float, diagonal: bool, hours: float = 36.0) -> dict:
    h_n = (N_CH * Q / (W * math.sqrt(S))) ** 0.6
    if diagonal:
        side = LENGTH / math.sqrt(2) + 2 * W
        n = math.ceil(side / dx)
        y, x = (np.mgrid[0:n, 0:n] + 0.5) * dx
        c = 1.5 * W  # centreline y = x + c (rows grow southwards)
        along = (x + y) / math.sqrt(2)
        across = (y - x - c) / math.sqrt(2)
        inflow = ("west", int((c - W) / dx), math.ceil((c + W) / dx))
        out_x = n * dx - c
        outflow = ("south", max(int((out_x - W) / dx), 0), min(math.ceil((out_x + W) / dx), n))
    else:
        nx, ny = math.ceil(LENGTH / dx), math.ceil(4 * W / dx)
        y, x = (np.mgrid[0:ny, 0:nx] + 0.5) * dx
        along, across = x, y - ny * dx / 2
        inflow = ("west", 0, ny)
        outflow = ("east", 0, ny)
    in_channel = np.abs(across) <= W / 2
    z = 100.0 - S * along + np.where(in_channel, 0.0, BANK)
    h0 = np.where(in_channel, h_n, 0.0)
    b = Boundaries2D(
        segments=[
            Segment(inflow[0], inflow[1], inflow[2], Discharge(Q)),
            Segment(outflow[0], outflow[1], outflow[2], NormalDepth(S)),
        ]
    )
    s = core.CoreSolver2D(z, h0, dx=dx, n=N_CH, boundaries=b, schedule="dynamic")
    s.run(hours * 3600.0)
    mid = in_channel & (np.abs(along - along[in_channel].mean()) < 0.15 * LENGTH)
    depth = float(np.median(s.h[mid]))
    channel_cells_across = W / dx * (math.sqrt(2) if diagonal else 1.0)
    return {
        "dx": dx,
        "diagonal": diagonal,
        "normal_depth": h_n,
        "model_depth": depth,
        "excess_m": depth - h_n,
        "conveyance_ratio": (h_n / depth) ** (5 / 3),
        "cells_across": channel_cells_across,
        "steps": int(s.steps),
    }


def one_cell_case(diagonal: bool, dx: float = 360.0, q: float = 5000.0, hours: float = 48.0):
    """A channel exactly one cell wide: straight along the grid, or a 45-degree staircase.

    The staircase's bed falls with straight-line distance, so its path is sqrt(2) longer and its
    slope along the path S/sqrt(2): part of the extra depth is real geometry. The rest is the
    energy lost turning 90 degrees at every step.
    """
    h_n = (N_CH * q / (dx * math.sqrt(S))) ** 0.6
    if not diagonal:
        nx, ny = int(LENGTH / dx), 5
        z = np.full((ny, nx), 200.0)
        z[2] = 100.0 - S * (np.arange(nx) + 0.5) * dx
        channel = np.zeros_like(z, dtype=bool)
        channel[2] = True
        segments = [Segment("west", 2, 3, Discharge(q)), Segment("east", 2, 3, NormalDepth(S))]
    else:
        m = int(LENGTH / dx / math.sqrt(2)) + 3
        z = np.full((m, m), 200.0)
        channel = np.zeros_like(z, dtype=bool)
        r = c = 0
        cells = []
        while r < m and c < m:  # right, down, right, down, ...
            cells.append((r, c))
            if len(cells) % 2:
                c += 1
            else:
                r += 1
        for rr, cc in cells:
            z[rr, cc] = 100.0 - S * (rr + cc) * dx / math.sqrt(2)
            channel[rr, cc] = True
        last = cells[-1]
        side, index = ("south", last[1]) if last[0] == m - 1 else ("east", last[0])
        segments = [
            Segment("north", 0, 1, Discharge(q)),
            Segment(side, index, index + 1, NormalDepth(S)),
        ]
    s = core.CoreSolver2D(
        z,
        np.where(channel, h_n, 0.0),
        dx=dx,
        n=N_CH,
        boundaries=Boundaries2D(segments=segments),
        schedule="dynamic",
    )
    s.run(hours * 3600.0)
    depths = s.h[channel]
    depth = float(np.median(depths[len(depths) // 3 : 2 * len(depths) // 3]))
    return {
        "dx": dx,
        "diagonal": diagonal,
        "normal_depth": h_n,
        "model_depth": depth,
        "extra_depth_fraction": depth / h_n - 1.0,
        "longer_path_depth": h_n * math.sqrt(2) ** 0.3 if diagonal else h_n,
    }


def main() -> int:
    results = []
    for dx in (360.0, 180.0, 90.0):
        for diagonal in (False, True):
            r = run_case(dx, diagonal)
            results.append(r)
            print(
                f"dx {dx:5.0f} m  {'diagonal' if diagonal else 'aligned ':8s}: depth "
                f"{r['model_depth']:6.2f} m vs normal {r['normal_depth']:.2f} m "
                f"(excess {r['excess_m']:+.2f} m; carries {r['conveyance_ratio']:.0%} of the "
                f"exact conveyance at that depth)",
                flush=True,
            )
    one_cell = {("diagonal" if d else "aligned"): one_cell_case(d) for d in (False, True)}
    for name, r in one_cell.items():
        print(
            f"one-cell channel, {name}: depth {r['model_depth']:.2f} m vs normal "
            f"{r['normal_depth']:.2f} m ({r['extra_depth_fraction']:+.0%})",
            flush=True,
        )
    out = Path(__file__).resolve().parents[1] / "figures" / "channel_orientation.json"
    out.parent.mkdir(exist_ok=True)
    out.write_text(json.dumps({"wide": results, "one_cell": one_cell}, indent=1), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
