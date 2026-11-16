"""Invert the river bed from the satellite water levels of one date (see ambaliya.calibrate).

    .venv/Scripts/python scripts/lokoja_calibrate.py --dx 360 --day 2022-09-19

Saves processed/lokoja/bed_<dx>m_<day>.npz (the calibrated bed and the history of level errors)
for use by scripts/lokoja_run.py --bed <file>. Only the calibration date's water levels are
used; the other image dates stay independent for validation.
"""

from __future__ import annotations

import argparse
import json
import time

import numpy as np

from ambaliya import calibrate, core, lokoja
from ambaliya.boundaries import TimeSeries
from ambaliya.data import geoglows


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--dx", type=float, default=360.0)
    p.add_argument("--day", default="2022-09-19")
    p.add_argument("--iterations", type=int, default=8)
    p.add_argument("--relax", type=float, default=0.8)
    p.add_argument("--reach-km", type=float, default=5.0)
    p.add_argument("--n-channel", type=float, default=lokoja.CHANNEL_MANNING)
    p.add_argument("--n-mult", type=float, default=1.0)
    a = p.parse_args(argv)

    case = lokoja.prepare(a.dx)
    reaches = calibrate.build_reaches(case, a.reach_km * 1000.0)
    observed = calibrate.observed_levels(case, reaches, a.day)
    print(f"{len(reaches.names)} reaches; observed levels in {np.isfinite(observed).sum()}")
    flows = {}
    for name, reach in (("niger", "niger_upstream"), ("benue", "benue_upstream")):
        d, q = geoglows.read_csv(geoglows.find_csv(geoglows.reach(reach)))
        flows[name] = float(q[d == np.datetime64(a.day)][0])
        case.hydrographs[name] = TimeSeries([0.0], [flows[name]])
    inflow = sum(flows.values())
    n_map = case.manning(a.n_channel, a.n_mult)
    base_z = case.z.copy()
    offset = np.zeros(len(reaches.names))
    z = base_z.copy()
    h, hu, hv = case.h0.copy(), None, None
    history = []
    t0 = time.perf_counter()
    for it in range(1, a.iterations + 1):
        s = core.CoreSolver2D(
            z, h, hu, hv, dx=a.dx, n=n_map, boundaries=case.boundaries(), schedule="dynamic"
        )
        calibrate.run_to_steady(s, inflow, log=lambda *x: None)
        model = calibrate.model_levels(case, reaches, s.h, z)
        err = model - observed
        rmse = float(np.sqrt(np.nanmean(err**2)))
        bias = float(np.nanmean(err))
        history.append(
            {
                "iteration": it,
                "rmse_m": rmse,
                "bias_m": bias,
                "max_abs_m": float(np.nanmax(np.abs(err))),
            }
        )
        print(
            f"iteration {it}: level error RMSE {rmse:.2f} m, bias {bias:+.2f} m, "
            f"max {np.nanmax(np.abs(err)):.2f} m  ({time.perf_counter() - t0:.0f} s)",
            flush=True,
        )
        # Fill reaches without observations from their branch, then smooth along the river.
        filled = err.copy()
        for branch in set(reaches.branch):
            idx = [k for k in range(len(err)) if reaches.branch[k] == branch]
            med = np.nanmedian(err[idx]) if np.isfinite(err[idx]).any() else np.nanmedian(err)
            for k in idx:
                if not np.isfinite(filled[k]):
                    filled[k] = med
        step = calibrate.smooth_along(filled, reaches)
        offset = np.clip(offset - a.relax * step, -30.0, 5.0)
        # Warm start: keep each channel cell's water level while its bed moves.
        eta = z + s.h
        z = base_z.copy()
        z[case.channel] = base_z[case.channel] + offset[reaches.label[case.channel]]
        h = np.maximum(0.0, eta - z)
        h[~case.channel] = s.h[~case.channel]
        hu, hv = s.hu, s.hv
    out = lokoja.cache_dir() / f"bed_{int(a.dx)}m_{a.day}.npz"
    np.savez_compressed(
        out, z=z, offset=offset, observed=observed, model=model, distance_km=reaches.distance_km
    )
    meta = {
        "dx": a.dx,
        "day": a.day,
        "flows": flows,
        "relax": a.relax,
        "reach_km": a.reach_km,
        "n_channel": a.n_channel,
        "n_mult": a.n_mult,
        "history": history,
        "reaches": reaches.names,
        "offset_m": offset.round(2).tolist(),
    }
    out.with_suffix(".json").write_text(json.dumps(meta, indent=1), encoding="utf-8")
    print(
        f"saved {out}; bed offsets (m): min {offset.min():.1f}, median {np.median(offset):.1f}, "
        f"max {offset.max():.1f}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
