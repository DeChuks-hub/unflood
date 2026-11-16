"""Simulate the 2022 Lokoja flood and score it against Sentinel-1 at each image time.

    .venv/Scripts/python scripts/lokoja_run.py --dx 360
    .venv/Scripts/python scripts/lokoja_run.py --dx 90 --n-mult 1.2 --name final_90m

The run folder (runs/<name>/) holds manifest.json, checkpoint.npz, depth maps at each image
time and the maximum depth. Rerunning the same command resumes an interrupted run.
"""

from __future__ import annotations

import argparse
import datetime as dt
import json
import sys

import numpy as np

from ambaliya import core, geo, lokoja, metrics
from ambaliya.paths import runs_dir
from ambaliya.runner import Schedule, run


def s1_time(day: str) -> dt.datetime:
    return dt.datetime.fromisoformat(f"{day}T{lokoja.S1_TIME_UTC}:00+00:00")


def score_maps(case, h: np.ndarray, day: str, flooded_depth: float = lokoja.FLOODED_DEPTH):
    obs = lokoja.observed_on_grid(case.dx, day)
    sim = (h > flooded_depth) & ~obs["permanent"]
    return metrics.scores(sim, obs["flooded"], obs["valid"]), sim, obs


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--dx", type=float, default=360.0, help="cell size (m): 90, 180 or 360")
    p.add_argument("--dem", default="fabdem", choices=["fabdem", "glo30"])
    p.add_argument(
        "--n-mult",
        type=float,
        default=1.0,
        help="multiplier on the land-cover Manning's n of the floodplain",
    )
    p.add_argument(
        "--n-channel",
        type=float,
        default=lokoja.CHANNEL_MANNING,
        help="Manning's n of the river channel",
    )
    p.add_argument("--burn", type=float, default=None, help="channel burn depth (m)")
    p.add_argument("--q-mult", type=float, default=1.0, help="multiplier on both inflows")
    p.add_argument(
        "--bed",
        default=None,
        help="calibrated bed file from scripts/lokoja_calibrate.py (bed_<dx>m_<day>.npz)",
    )
    p.add_argument("--until", default="2022-11-07", help="end date (UTC midnight)")
    p.add_argument("--threads", type=int, default=0, help="OpenMP threads (0: default)")
    p.add_argument("--name", default=None, help="run folder name")
    p.add_argument("--quiet", action="store_true")
    a = p.parse_args(argv)

    case = lokoja.prepare(a.dx, dem=a.dem, burn=a.burn)
    if a.bed:
        bed_path = lokoja.cache_dir() / a.bed if not str(a.bed).count("/") else a.bed
        z_cal = np.load(bed_path)["z"]
        if z_cal.shape != case.z.shape:
            raise ValueError("calibrated bed has a different grid")
        case.h0 = np.where(case.channel, np.maximum(case.z + case.h0 - z_cal, 0.0), 0.0)
        case.z = z_cal
    if a.q_mult != 1.0:
        from ambaliya.boundaries import TimeSeries

        case.hydrographs = {
            k: TimeSeries(ts.times, ts.values * a.q_mult) for k, ts in case.hydrographs.items()
        }
    name = a.name or f"lokoja_{int(a.dx)}m_{a.dem}_nc{a.n_channel:.3f}_fp{a.n_mult:.2f}" + (
        f"_burn{a.burn:g}" if a.burn is not None else ""
    ) + (f"_q{a.q_mult:.2f}" if a.q_mult != 1.0 else "") + ("_bedcal" if a.bed else "")
    run_dir = runs_dir() / name
    if a.threads:
        core.set_num_threads(a.threads)
    solver = core.CoreSolver2D(
        case.z,
        case.h0,
        dx=a.dx,
        n=case.manning(a.n_channel, a.n_mult),
        boundaries=case.boundaries(),
        schedule="dynamic",
    )
    t_end = case.seconds(dt.datetime.fromisoformat(f"{a.until}T00:00:00+00:00"))
    outputs = {
        day: case.seconds(s1_time(day))
        for day in lokoja.S1_FLOOD_DATES
        if case.seconds(s1_time(day)) <= t_end
    }

    def on_output(day, s):
        h = s.h
        np.savez_compressed(run_dir / f"depth_{day}.npz", h=h.astype(np.float32))
        sc, _, _ = score_maps(case, h, day)
        print(
            f"  {day}: CSI {sc.csi:.3f}  hit rate {sc.hit_rate:.3f}  FAR "
            f"{sc.false_alarm_ratio:.3f}  bias {sc.bias:.3f}",
            flush=True,
        )
        return sc.as_dict()

    manifest = {
        "case": "lokoja_2022",
        "parameters": {
            "dx": a.dx,
            "dem": a.dem,
            "n_mult": a.n_mult,
            "n_channel": a.n_channel,
            "q_mult": a.q_mult,
            "bed": a.bed,
            "burn": case.burn,
            "segments": case.segments,
            "t0": case.t0.isoformat(),
            "until": a.until,
            "flooded_depth": lokoja.FLOODED_DEPTH,
            "downstream_slope": lokoja.DOWNSTREAM_SLOPE,
        },
        "grid": json.loads(case.grid.to_json()),
    }
    try:
        from ambaliya.data.download import read_log

        manifest["inputs"] = {
            k: {"sha256": v["sha256"], "size": v["size"]} for k, v in read_log().items()
        }
    except (OSError, ValueError):
        pass
    man = run(
        solver,
        Schedule(t_end=t_end, outputs=outputs),
        run_dir,
        manifest,
        on_output=on_output,
        log=(lambda *_: None) if a.quiet else print,
    )
    np.savez_compressed(run_dir / "h_max.npz", h_max=solver.h_max.astype(np.float32))
    geo.write_geotiff(run_dir / "h_max.tif", solver.h_max.astype(np.float32), case.grid)
    print(f"done: {man['steps']} steps, {man['wall_seconds'] / 60:.1f} min wall clock")
    for day, sc in man["outputs"].items():
        print(
            f"{day}: CSI {sc['csi']:.3f}  H {sc['hit_rate']:.3f}  FAR "
            f"{sc['false_alarm_ratio']:.3f}  bias {sc['bias']:.3f}"
        )
    return 0


if __name__ == "__main__":
    sys.exit(main())
