"""Calibration as an inverse problem: the river bed from satellite water levels, then roughness.

Why the bed? A DEM records the water surface, not the river bed, so the depth of the channel
below it is unknown. A single guessed depth left the simulated rivers 4-6 m above the levels
the satellite observed, whatever the roughness (docs/METHOD.md, "Lokoja diagnosis").

How we observe a water level from space: the radar map shows where the water is; the DEM height
along the edge of that water is the height of the water surface there (the "waterline" method).
We take the median edge height in each ~5 km reach of river.

The inversion (a fixed-point iteration, like a Newton step with the Jacobian taken as 1):

    for each reach k:  bed_k <- bed_k - relax * (level_model_k - level_observed_k)

Lowering the bed by 1 m lowers the simulated level by a little less than 1 m (a deeper channel
needs less depth above the old bed), so a relaxation below 1 converges without overshooting.
Each iteration runs the model at constant flow until storage stops changing.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np


@dataclass
class Reaches:
    """Channel cells grouped into reaches along each river."""

    label: np.ndarray  # (ny, nx) reach index of every cell's nearest path cell (-1: none)
    names: list[str]  # e.g. "niger 15 km" (distance upstream of the outlet)
    distance_km: np.ndarray  # along-river distance of each reach from the outlet
    branch: list[str]


def build_reaches(case, length_m: float = 5000.0) -> Reaches:
    """Split the channel network into reaches of about ``length_m`` along the river."""
    from scipy.ndimage import distance_transform_edt

    ny, nx = case.grid.shape
    dist = {}  # path cell -> distance to the outlet along its path
    members = {}
    for name, path in case.paths.items():
        d = 0.0
        prev = path[-1]
        for cell in reversed(path):
            d += case.dx * (abs(cell[0] - prev[0]) + abs(cell[1] - prev[1]))
            prev = cell
            dist[cell] = min(dist.get(cell, np.inf), d)
            members.setdefault(cell, set()).add(name)
    keys = {}
    path_label = np.full((ny, nx), -1, dtype=int)
    names, dists, branches = [], [], []
    for cell, d in dist.items():
        branch = "main" if len(members[cell]) > 1 else next(iter(members[cell]))
        key = (branch, int(d // length_m))
        if key not in keys:
            keys[key] = len(names)
            names.append(
                f"{branch} {key[1] * length_m / 1000:.0f}-{(key[1] + 1) * length_m / 1000:.0f} km"
            )
            dists.append((key[1] + 0.5) * length_m / 1000)
            branches.append(branch)
        path_label[cell] = keys[key]
    on_path = path_label >= 0
    _, (iy, ix) = distance_transform_edt(~on_path, return_indices=True)
    label = path_label[iy, ix]
    return Reaches(label, names, np.array(dists), branches)


def observed_levels(case, reaches: Reaches, day: str, max_km: float = 8.0) -> np.ndarray:
    """Median DEM height of the observed water's edge in each reach (NaN if too few edges)."""
    from scipy.ndimage import binary_erosion, distance_transform_edt

    from ambaliya import lokoja

    st = lokoja.static_30m()
    obs = lokoja.observations_30m()["arrays"]
    f = round(case.dx / 30)
    water = obs[f"water_{day.replace('-', '')}"] & obs["region"]
    land = ~water & obs["region"]
    near_land = np.zeros_like(water)
    near_land[1:, :] |= land[:-1, :]
    near_land[:-1, :] |= land[1:, :]
    near_land[:, 1:] |= land[:, :-1]
    near_land[:, :-1] |= land[:, 1:]
    edge = water & ~binary_erosion(water) & near_land
    # Reach of each 30 m cell = reach of its model cell's nearest path cell, if close enough.
    on_path = np.zeros(case.grid.shape, dtype=bool)
    for path in case.paths.values():
        for cell in path:
            on_path[cell] = True
    distance = distance_transform_edt(~on_path) * case.dx / 1000.0
    lab = np.where(distance <= max_km, reaches.label, -1)
    lab30 = np.repeat(np.repeat(lab, f, axis=0), f, axis=1)
    heights = st["fabdem"]
    out = np.full(len(reaches.names), np.nan)
    for k in range(len(reaches.names)):
        m = edge & (lab30 == k)
        if m.sum() >= 20:
            out[k] = np.median(heights[m])
    return out


def model_levels(case, reaches: Reaches, h: np.ndarray, z: np.ndarray) -> np.ndarray:
    """Median simulated water level over the channel cells of each reach."""
    eta = np.where(h > 0.05, z + h, np.nan)
    out = np.full(len(reaches.names), np.nan)
    for k in range(len(reaches.names)):
        m = case.channel & (reaches.label == k)
        if m.any():
            out[k] = np.nanmedian(eta[m])
    return out


def run_to_steady(
    solver,
    inflow_m3s: float,
    chunk_s: float = 43200.0,
    tol: float = 0.01,
    max_days: float = 8.0,
    log=print,
) -> float:
    """Advance until storage changes by less than ``tol`` of the inflow over one chunk."""
    t_end = solver.t + max_days * 86400.0
    while solver.t < t_end:
        v0 = solver.volume()
        solver.run(solver.t + chunk_s)
        rate = (solver.volume() - v0) / chunk_s
        log(
            f"    t {solver.t / 86400:5.2f} d: storage change {rate:8.0f} m3/s "
            f"({rate / inflow_m3s:+.1%} of inflow)"
        )
        if abs(rate) < tol * inflow_m3s:
            break
    return rate


def smooth_along(values: np.ndarray, reaches: Reaches) -> np.ndarray:
    """Three-point moving average of per-reach values along each branch (NaNs ignored)."""
    out = values.copy()
    for branch in set(reaches.branch):
        idx = [k for k in range(len(values)) if reaches.branch[k] == branch]
        idx.sort(key=lambda k: reaches.distance_km[k])
        v = values[idx]
        for j, k in enumerate(idx):
            window = v[max(j - 1, 0) : j + 2]
            if np.isfinite(window).any():
                out[k] = np.nanmean(window)
    return out
