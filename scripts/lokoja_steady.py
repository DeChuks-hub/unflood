"""Steady-flow experiment: hold both inflows constant and compare river levels with the
waterline the satellite observed on the same date.

    .venv/Scripts/python scripts/lokoja_steady.py --dx 180 --day 2022-09-19 --days 4

Used to separate resolution effects from parameter effects: unlike a full-season run, a few
simulated days at constant flow are cheap even at 90 m.
"""

from __future__ import annotations

import argparse
import json
import time

import numpy as np
from scipy.ndimage import binary_erosion

from ambaliya import core, lokoja
from ambaliya.boundaries import TimeSeries
from ambaliya.data import geoglows
from ambaliya.paths import runs_dir

ZONES = {"north": (0.0, 0.27), "lokoja": (0.35, 0.50), "south": (0.65, 1.0)}  # row fractions


def observed_waterline(day: str) -> dict[str, float]:
    st = lokoja.static_30m()
    obs = lokoja.observations_30m()["arrays"]
    water = obs[f"water_{day.replace('-', '')}"] & obs["region"]
    edge = water & ~binary_erosion(water)
    ny = edge.shape[0]
    out = {}
    for name, (a, b) in ZONES.items():
        m = np.zeros_like(edge)
        m[int(a * ny) : int(b * ny)] = edge[int(a * ny) : int(b * ny)]
        out[name] = float(np.median(st["fabdem"][m]))
    return out


def model_levels(case, h) -> dict[str, float]:
    eta = np.where(h > 0.05, case.z + h, np.nan)
    ny = h.shape[0]
    out = {}
    for name, (a, b) in ZONES.items():
        rows = slice(int(a * ny), int(b * ny))
        out[name] = float(np.nanmedian(eta[rows][case.channel[rows]]))
    return out


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--dx", type=float, default=360.0)
    p.add_argument("--day", default="2022-09-19")
    p.add_argument("--days", type=float, default=4.0, help="simulated days at constant flow")
    p.add_argument("--burn", type=float, default=None)
    p.add_argument("--n-mult", type=float, default=1.0, help="floodplain multiplier")
    p.add_argument("--n-channel", type=float, default=lokoja.CHANNEL_MANNING)
    p.add_argument("--dem", default="fabdem")
    p.add_argument("--q-mult", type=float, default=1.0, help="multiplier on both inflows")
    a = p.parse_args(argv)

    case = lokoja.prepare(a.dx, dem=a.dem, burn=a.burn)
    flows = {}
    for name, reach in (("niger", "niger_upstream"), ("benue", "benue_upstream")):
        d, q = geoglows.read_csv(geoglows.find_csv(geoglows.reach(reach)))
        flows[name] = float(q[d == np.datetime64(a.day)][0]) * a.q_mult
        case.hydrographs[name] = TimeSeries([0.0], [flows[name]])
    s = core.CoreSolver2D(
        case.z,
        case.h0,
        dx=a.dx,
        n=case.manning(a.n_channel, a.n_mult),
        boundaries=case.boundaries(),
        schedule="dynamic",
    )
    t0 = time.perf_counter()
    history = []
    for day in range(1, int(a.days) + 1):
        s.run(day * 86400.0)
        history.append({"day": day, **model_levels(case, s.h)})
        print(
            f"day {day}: "
            + ", ".join(f"{k} {v:.2f}" for k, v in history[-1].items() if k != "day"),
            flush=True,
        )
    obs = observed_waterline(a.day)
    result = {
        "dx": a.dx,
        "dem": a.dem,
        "burn": case.burn["depth"],
        "n_mult": a.n_mult,
        "n_channel": a.n_channel,
        "flows": flows,
        "observed_waterline": obs,
        "model": history[-1],
        "steps": s.steps,
        "wall_s": time.perf_counter() - t0,
    }
    print(json.dumps(result, indent=1))
    out = runs_dir() / "steady"
    out.mkdir(parents=True, exist_ok=True)
    tag = (
        f"{a.day}_{int(a.dx)}m_{a.dem}_burn{case.burn['depth']:.1f}_nc{a.n_channel:.3f}"
        f"_fp{a.n_mult:.2f}_q{a.q_mult:.2f}"
    )
    (out / f"{tag}.json").write_text(json.dumps(result, indent=1), encoding="utf-8")
    np.savez_compressed(out / f"{tag}.npz", h=s.h.astype(np.float32))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
