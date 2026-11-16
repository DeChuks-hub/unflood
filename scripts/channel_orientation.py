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
    out = Path(__file__).resolve().parents[1] / "figures" / "channel_orientation.json"
    out.parent.mkdir(exist_ok=True)
    out.write_text(json.dumps(results, indent=1), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
