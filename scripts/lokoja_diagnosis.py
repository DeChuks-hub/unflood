"""The numbers behind the Lokoja diagnosis, recomputed from the data (figures/lokoja_diagnosis.json).

    .venv/Scripts/python scripts/lokoja_diagnosis.py

1. How fragmented the satellite's low-water channel is on each grid (each gap acts as a weir).
2. Geolocation of the radar maps with and without the terrain correction: the overlap of dark
   pixels with the JRC permanent-water map on a dry-season date.
3. Constant-flow experiments: simulated river levels against the observed waterline for a
   range of discharge multipliers and burn depths, and the multiplier that matches on average.
4. Water-level errors (model minus observed waterline) on 13 Oct for the main season runs.
5. The observed flooded area on each image date.
"""

from __future__ import annotations

import glob
import json
import sys
from pathlib import Path

import numpy as np

from ambaliya import calibrate, core, floodmap, geo, lokoja
from ambaliya.boundaries import TimeSeries
from ambaliya.data import geoglows
from ambaliya.data import sentinel1 as s1
from ambaliya.paths import raw_dir, runs_dir

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import lokoja_steady

FOUR = np.array([[0, 1, 0], [1, 1, 1], [0, 1, 0]])
MAIN_RUNS = {
    "as_set_up": "grid_360m_q1.00_fp1.00",
    "bed_inverted": "lokoja_360m_fabdem_nc0.030_fp1.00_bedcal",
    "calibrated": lokoja.calibrated_runs(ROOT / "figures" / "calibration_grid.json")[
        "calibrated_360"
    ],
}


def fragmentation() -> dict:
    from scipy.ndimage import label

    st = lokoja.static_30m()
    out = {}
    for dx in (360, 180, 90):
        f = dx // 30
        wide = floodmap.aggregate_fraction(st["occurrence"] >= lokoja.RIVER_OCCURRENCE, f) >= 0.5
        _, pieces = label(wide, structure=FOUR)
        _, network = label(lokoja.prepare(float(dx)).channel, structure=FOUR)
        out[f"{dx}m"] = {"satellite_channel_pieces": int(pieces), "network_pieces": int(network)}
    return out


def geolocation() -> dict:
    from scipy.signal import fftconvolve

    g = lokoja.grid(30)
    dem = geo.warp_to_grid(
        sorted(glob.glob(str(raw_dir() / "glo30" / "*.tif"))), g, resampling="bilinear"
    )
    occ = geo.warp_to_grid(
        raw_dir() / "gsw" / "occurrence_0E_10Nv1_4_2021.tif", g, resampling="nearest"
    )
    jrc = ((occ >= 90) & (occ <= 100)).astype(float)
    iid = lokoja.s1_item_id("2022-02-15")
    dn, lines, pixels, _ = s1.load_window(iid)
    d = s1.scene_dir(iid)
    sigma0 = s1.calibrate(dn, (d / "calibration-vv.xml").read_text(encoding="utf-8"), lines, pixels)
    gg = s1.parse_geolocation((d / "annotation-vv.xml").read_text(encoding="utf-8"))
    out = {}
    for tc in (False, True):
        db = floodmap.to_db(s1.geocode(sigma0, lines, pixels, gg, g, dem, terrain_correction=tc))
        dark = np.nan_to_num((db < -18).astype(float))
        a, b = dark - dark.mean(), jrc - jrc.mean()
        cc = fftconvolve(a, b[::-1, ::-1], mode="same")
        iy, ix = np.unravel_index(np.argmax(cc), cc.shape)
        key = "terrain_corrected" if tc else "uncorrected"
        out[key] = {
            "overlap": float((dark * jrc).sum() / jrc.sum()),
            "best_shift_cells": [int(iy - cc.shape[0] // 2), int(ix - cc.shape[1] // 2)],
        }
    return out


def steady_scan(day: str = "2022-09-19") -> dict:
    observed = lokoja_steady.observed_waterline(day)
    rows = []
    for burn in (6.0, 10.0):
        case0 = lokoja.prepare(360.0, burn=burn)
        for q_mult in (1.0, 0.7, 0.5, 0.35):
            case = lokoja.prepare(360.0, burn=burn)
            flows = 0.0
            for name, reach in (("niger", "niger_upstream"), ("benue", "benue_upstream")):
                dd, qq = geoglows.read_csv(geoglows.find_csv(geoglows.reach(reach)))
                value = float(qq[dd == np.datetime64(day)][0]) * q_mult
                case.hydrographs[name] = TimeSeries([0.0], [value])
                flows += value
            s = core.CoreSolver2D(
                case.z,
                case.h0,
                dx=360.0,
                n=case.manning(),
                boundaries=case.boundaries(),
                schedule="dynamic",
            )
            s.run(5 * 86400.0)
            model = lokoja_steady.model_levels(case0, s.h)
            err = {k: model[k] - observed[k] for k in observed}
            rows.append(
                {
                    "burn_m": burn,
                    "q_mult": q_mult,
                    "errors_m": err,
                    "mean_error_m": float(np.mean(list(err.values()))),
                }
            )
            print(
                f"  burn {burn:4.1f} m, discharge x{q_mult:.2f}: mean level error "
                f"{rows[-1]['mean_error_m']:+.2f} m",
                flush=True,
            )
    # The discharge multiplier where the mean level error crosses zero, for each burn depth.
    matching = {}
    for burn in (6.0, 10.0):
        pts = sorted((r["q_mult"], r["mean_error_m"]) for r in rows if r["burn_m"] == burn)
        qs, es = zip(*pts, strict=True)
        matching[f"{burn:g}"] = float(np.interp(0.0, es, qs)) if min(es) < 0 < max(es) else None
    return {"day": day, "observed_waterline_m": observed, "rows": rows, "matching_q_mult": matching}


def level_errors(day: str = "2022-10-13") -> dict:
    case = lokoja.prepare(360.0)
    reaches = calibrate.build_reaches(case, 5000.0)
    observed = calibrate.observed_levels(case, reaches, day)
    out = {}
    for label, run in MAIN_RUNS.items():
        h = np.load(runs_dir() / run / f"depth_{day}.npz")["h"]
        man = json.loads((runs_dir() / run / "manifest.json").read_text(encoding="utf-8"))
        bed = man["parameters"].get("bed")
        z = np.load(lokoja.cache_dir() / bed)["z"] if bed else case.z
        err = calibrate.model_levels(case, reaches, h, z) - observed
        out[label] = {}
        for branch in ("niger", "benue", "main"):
            idx = [k for k in range(len(err)) if reaches.branch[k] == branch]
            e = err[idx]
            out[label][branch] = {
                "median_m": float(np.nanmedian(e)),
                "min_m": float(np.nanmin(e)),
                "max_m": float(np.nanmax(e)),
            }
    return {"day": day, "runs": MAIN_RUNS, "errors": out}


def flooded_areas() -> dict:
    obs = lokoja.observations_30m()["arrays"]
    return {
        d: float(obs[f"flood_{d.replace('-', '')}"].sum() * 900 / 1e6)
        for d in lokoja.S1_FLOOD_DATES
    }


def main() -> int:
    out = {}
    print("channel fragmentation", flush=True)
    out["fragmentation"] = fragmentation()
    print("geolocation", flush=True)
    out["geolocation"] = geolocation()
    print("level errors", flush=True)
    out["level_errors"] = level_errors()
    out["observed_flood_km2"] = flooded_areas()
    print("constant-flow scan", flush=True)
    out["steady_scan"] = steady_scan()
    (ROOT / "figures" / "lokoja_diagnosis.json").write_text(
        json.dumps(out, indent=1), encoding="utf-8"
    )
    print(json.dumps({k: out[k] for k in ("fragmentation", "geolocation")}, indent=1))
    print("matching discharge multiplier:", out["steady_scan"]["matching_q_mult"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
