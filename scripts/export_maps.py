"""Export a Lokoja run as GIS files anyone can open in QGIS or any other GIS.

    .venv/Scripts/python scripts/export_maps.py                     # the calibrated 360 m run
    .venv/Scripts/python scripts/export_maps.py --run calibrated_90   # the same settings at 90 m

--run takes a run folder under runs/ or one of calibrated_360, calibrated_180 and calibrated_90,
which name the grid search's best setting (figures/calibration_grid.json) on that grid.

Writes <data>/exports/<run>/ (outputs never go in git):

    max_depth.tif                     deepest simulated water over the season (m)
    depth_<date>.tif                  simulated water depth at each Sentinel-1 image time (m)
    comparison_<date>.tif             1 hit, 2 miss, 3 false alarm, 0 dry in both, 4 normal
                                      water (not scored), 255 outside the scored zone
    simulated_flood_<date>.geojson    simulated flood (depth > 0.1 m, normal water removed)
    observed_flood_<date>.geojson     the Sentinel-1 flood on the same grid
    README.txt                        what each file is, the scores, credits and licence

Rasters are on the model grid in UTM zone 32N (EPSG:32632); GeoJSON polygons are in WGS84
longitude/latitude. Every file carries the data credits and the licence (src/ambaliya/credits.py).
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

from ambaliya import credits, geo, lokoja, metrics
from ambaliya.paths import data_dir, runs_dir

ROOT = Path(__file__).resolve().parents[1]
NOT_SCORED, PERMANENT = 255, 4


def resolve_run(name: str | None) -> str:
    """A run folder name; the calibrated_* labels and None (calibrated_360) are looked up."""
    runs = lokoja.calibrated_runs(ROOT / "figures" / "calibration_grid.json")
    return runs.get(name or "calibrated_360", name)


def feature_collection(geometries: list[dict], **properties) -> dict:
    return {
        "type": "FeatureCollection",
        "features": [
            {"type": "Feature", "geometry": g, "properties": dict(properties)} for g in geometries
        ],
    }


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument(
        "--run",
        default=None,
        help="run folder under runs/, or calibrated_360 (default), calibrated_180 or calibrated_90",
    )
    a = p.parse_args(argv)
    run = resolve_run(a.run)
    man = json.loads((runs_dir() / run / "manifest.json").read_text(encoding="utf-8"))
    dx = float(man["parameters"]["dx"])
    grid = lokoja.grid(dx)
    out = data_dir() / "exports" / run
    out.mkdir(parents=True, exist_ok=True)
    tags = {
        "LICENCE": credits.LICENCE,
        "CREDITS": " ".join(credits.CREDITS),
        "DISCLAIMER": credits.DISCLAIMER,
        "RUN": run,
    }

    h_max = np.load(runs_dir() / run / "h_max.npz")["h_max"].astype(np.float32)
    geo.write_geotiff(
        out / "max_depth.tif",
        h_max,
        grid,
        tags={**tags, "CONTENT": "maximum simulated water depth (m)"},
    )
    lines = []
    for day, score in man["outputs"].items():
        h = np.load(runs_dir() / run / f"depth_{day}.npz")["h"].astype(np.float32)
        geo.write_geotiff(
            out / f"depth_{day}.tif",
            h,
            grid,
            tags={**tags, "CONTENT": f"simulated water depth (m), {day} 17:46 UTC"},
        )
        o = lokoja.observed_on_grid(dx, day)
        simulated = (h > lokoja.FLOODED_DEPTH) & ~o["permanent"]
        cat = metrics.category_map(simulated, o["flooded"], o["valid"]).astype(np.int16)
        comparison = np.where(cat == metrics.EXCLUDED, NOT_SCORED, cat).astype(np.uint8)
        comparison[o["permanent"]] = PERMANENT
        geo.write_geotiff(
            out / f"comparison_{day}.tif",
            comparison,
            grid,
            nodata=NOT_SCORED,
            tags={
                **tags,
                "CONTENT": "1 hit, 2 miss, 3 false alarm, 0 dry in both, "
                "4 normal water (not scored), 255 not scored",
            },
        )
        meta = {
            "licence": credits.LICENCE,
            "credits": list(credits.CREDITS),
            "disclaimer": credits.DISCLAIMER,
            "run": run,
            "date": day,
        }
        for name, mask, what in (
            ("simulated_flood", simulated & o["valid"], "simulated"),
            ("observed_flood", o["flooded"] & o["valid"], "observed by Sentinel-1"),
        ):
            fc = feature_collection(geo.mask_to_lonlat_polygons(mask, grid), kind=what, date=day)
            fc["metadata"] = meta  # a foreign member, allowed by RFC 7946
            (out / f"{name}_{day}.geojson").write_text(
                json.dumps(fc, ensure_ascii=False, separators=(",", ":")), encoding="utf-8"
            )
        lines.append(
            f"  {day}: CSI {score['csi']:.2f}, hit rate {score['hit_rate']:.2f}, "
            f"false-alarm ratio {score['false_alarm_ratio']:.2f}, bias {score['bias']:.2f}"
        )

    par = man["parameters"]
    readme = "\n".join(
        [
            f"Ambaliya: the 2022 Lokoja flood, model run {run}",
            "",
            (
                f"Grid {dx:g} m, UTM zone 32N (EPSG:32632); discharge x{par['q_mult']:g}, floodplain "
                f"roughness x{par['n_mult']:g}; {man['t'] / 86400:.0f} days from {par['t0'][:10]}."
            ),
            "Scores against the Sentinel-1 flood maps (normal river water not scored):",
            *lines,
            "",
            "Files: see the docstring of scripts/export_maps.py in the Ambaliya repository.",
            "Open the .tif and .geojson files in QGIS (free) or any GIS.",
            "",
            "DISCLAIMER: " + credits.DISCLAIMER,
            "",
            "LICENCE: " + credits.LICENCE,
            "",
            "CREDITS:",
            *("  " + c for c in credits.CREDITS),
            "",
        ]
    )
    (out / "README.txt").write_text(readme, encoding="utf-8")
    total = sum(f.stat().st_size for f in out.iterdir()) / 1e6
    print(f"wrote {len(list(out.iterdir()))} files ({total:.1f} MB) to {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
