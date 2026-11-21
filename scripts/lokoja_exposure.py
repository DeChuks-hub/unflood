"""How many people lived in the flooded area? WorldPop 2020 population over the 2022 floods.

    .venv/Scripts/python scripts/lokoja_exposure.py

Population: WorldPop 2020 counts for Nigeria, constrained to building footprints (about 100 m).
Each population cell counts in proportion to the fraction of it that is flooded, so nobody is
counted twice or lost between the grids (30 m observation, 90 or 360 m model, 100 m population).
Normal river water is excluded, as in the scores.

- Observed: the Sentinel-1 flood. A lower bound: radar misses water among buildings, which is
  where people live.
- Simulated: the calibrated model on the 360 m and 90 m grids, which floods too much.

Living in a flooded cell is not the same as being displaced or harmed, and the population is the
2020 estimate. Writes figures/lokoja_exposure.json.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from ambaliya import geo, lokoja
from ambaliya.paths import raw_dir, runs_dir

ROOT = Path(__file__).resolve().parents[1]
FIG = ROOT / "figures"
POPULATION = "worldpop/nga_ppp_2020_constrained.tif"


def population_grid():
    """WorldPop counts over the model domain (no data as 0) and their lon/lat grid."""
    import rasterio
    from rasterio.windows import from_bounds

    w, s, e, n = lokoja.grid(360).lonlat_bounds(margin=0.01)
    with rasterio.open(raw_dir() / POPULATION) as src:
        win = from_bounds(w, s, e, n, src.transform).round_offsets().round_lengths()
        pop = src.read(1, window=win).astype(np.float64)
        t = src.window_transform(win)
        nodata = src.nodata
    pop[(pop == nodata) | ~np.isfinite(pop) | (pop < 0)] = 0.0
    grid = geo.Grid("EPSG:4326", t.c, t.f, t.a, pop.shape[1], pop.shape[0])
    return pop, grid


def fraction_on(mask: np.ndarray, grid: geo.Grid, target: geo.Grid) -> np.ndarray:
    """Fraction of each target cell covered by the True cells of ``mask`` (on ``grid``)."""
    from rasterio.enums import Resampling
    from rasterio.warp import reproject

    out = np.zeros(target.shape, dtype=np.float64)
    reproject(
        source=mask.astype(np.float64),
        destination=out,
        src_transform=grid.transform,
        src_crs=grid.crs,
        dst_transform=target.transform,
        dst_crs=target.crs,
        resampling=Resampling.average,
    )
    return np.clip(out, 0.0, 1.0)


def main() -> int:
    pop, pgrid = population_grid()
    g30 = lokoja.grid(30)
    obs = lokoja.observations_30m()["arrays"]
    names = lokoja.calibrated_runs(FIG / "calibration_grid.json")
    runs = {k: names[k] for k in ("calibrated_360", "calibrated_90")}
    domain = fraction_on(np.ones(g30.shape, bool), g30, pgrid)
    region = fraction_on(obs["region"], g30, pgrid)
    out = {
        "population_domain": float((pop * domain).sum()),
        "population_floodable_zone": float((pop * region).sum()),
        "dates": {},
    }
    for day in lokoja.S1_FLOOD_DATES:
        key = day.replace("-", "")
        observed = obs[f"flood_{key}"] & obs["region"]
        row = {"observed": float((pop * fraction_on(observed, g30, pgrid)).sum())}
        for label, run in runs.items():
            path = runs_dir() / run / f"depth_{day}.npz"
            if not path.exists():
                continue
            dx = float(
                json.loads((runs_dir() / run / "manifest.json").read_text("utf-8"))["parameters"][
                    "dx"
                ]
            )
            o = lokoja.observed_on_grid(dx, day)
            h = np.load(path)["h"]
            simulated = (h > lokoja.FLOODED_DEPTH) & ~o["permanent"] & o["valid"]
            row[label] = float((pop * fraction_on(simulated, lokoja.grid(dx), pgrid)).sum())
        out["dates"][day] = row
        print(f"{day}: " + ", ".join(f"{k} {v:,.0f}" for k, v in row.items()))
    print(
        f"population in the domain {out['population_domain']:,.0f}; in the floodable zone "
        f"{out['population_floodable_zone']:,.0f}"
    )
    (FIG / "lokoja_exposure.json").write_text(json.dumps(out, indent=1), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
