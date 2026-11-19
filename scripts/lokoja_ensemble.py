"""Parameter uncertainty from the calibration grid: how many of the 15 settings flood each cell?

    .venv/Scripts/python scripts/lokoja_ensemble.py

All 15 discharge-and-roughness settings score within a few hundredths of each other at the peak
(equifinality), so flood extent cannot pick one. Counting the settings that flood each cell
separates errors that tuning could fix (some settings get the cell right) from structural ones
(every setting floods a cell the satellite saw dry, or none floods a cell it saw wet). The count
is a measure of parameter uncertainty, not a calibrated probability.

Writes figures/lokoja_ensemble.json and figures/lokoja_ensemble.png, and the share of settings
as a GeoTIFF under <data>/exports/ensemble_360m/ (with the data credits and licence).
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from ambaliya import credits, geo, lokoja, plotting
from ambaliya.paths import data_dir, runs_dir

ROOT = Path(__file__).resolve().parents[1]
FIG = ROOT / "figures"
DX = 360.0
SHOWN = ("2022-10-13", "2022-11-06")


def flooded(run: str, day: str, permanent: np.ndarray) -> np.ndarray:
    h = np.load(runs_dir() / run / f"depth_{day}.npz")["h"]
    return (h > lokoja.FLOODED_DEPTH) & ~permanent


def analyse(runs: list[str], best: str, day: str) -> tuple[dict, np.ndarray, dict]:
    o = lokoja.observed_on_grid(DX, day)
    valid, obs = o["valid"], o["flooded"] & o["valid"]
    count = sum(flooded(r, day, o["permanent"]).astype(int) for r in runs)
    n = len(runs)
    always, never = (count == n) & valid, (count == 0) & valid
    sometimes = valid & ~always & ~never
    cell_km2 = (DX / 1000) ** 2
    best_sim = flooded(best, day, o["permanent"]) & valid
    false_alarms = best_sim & ~obs
    misses = obs & ~best_sim

    def pct(part, whole):
        return float(100 * part.sum() / whole.sum()) if whole.any() else None

    share = np.where(valid, count / n, np.nan)
    bins = {
        "none": count == 0,
        "under half": (count > 0) & (count < n / 2),
        "half or more": (count >= n / 2) & (count < n),
        "all": count == n,
    }
    out = {
        "always_km2": float(always.sum() * cell_km2),
        "sometimes_km2": float(sometimes.sum() * cell_km2),
        "observed_km2": float(obs.sum() * cell_km2),
        "observed_in_always_pct": pct(obs & always, obs),
        "observed_in_sometimes_pct": pct(obs & sometimes, obs),
        "observed_in_never_pct": pct(obs & never, obs),
        "best_false_alarms_in_always_pct": pct(false_alarms & always, false_alarms),
        "best_misses_in_never_pct": pct(misses & never, misses),
        "observed_frequency_by_settings": {
            k: pct(obs & b & valid, b & valid) for k, b in bins.items()
        },
    }
    return out, share, o


def figure(plt, panels: list[tuple[str, np.ndarray, dict]], n: int, grid) -> None:
    from matplotlib import patheffects
    from matplotlib.colors import BoundaryNorm, LinearSegmentedColormap

    ramp = ["#9ec5f4", "#6da7ec", "#3987e5", "#256abf", "#184f95", "#0d366b"]  # blue 200-700
    cmap = LinearSegmentedColormap.from_list("share", ramp, N=n)
    norm = BoundaryNorm(np.arange(0.5, n + 1.5), cmap.N)
    w, s, e, nn = (v / 1000 for v in grid.bounds)
    fig, axes = plt.subplots(1, len(panels), figsize=(5.2 * len(panels), 6.4), sharey=True)
    for ax, (day, share, o) in zip(np.atleast_1d(axes), panels, strict=True):
        background = np.full(share.shape + (3,), 1.0)
        background[o["valid"]] = (0.941, 0.937, 0.925)  # scored zone, never flooded
        background[o["permanent"]] = (0.839, 0.835, 0.812)  # normal water, not scored
        ax.imshow(background, extent=(w, e, s, nn), interpolation="nearest")
        count = np.where(share > 0, np.round(share * n), np.nan)
        im = ax.imshow(count, extent=(w, e, s, nn), cmap=cmap, norm=norm, interpolation="nearest")
        outline = ax.contour(
            o["flooded"] & o["valid"],
            levels=[0.5],
            colors=plotting.INK,
            linewidths=0.6,
            extent=(w, e, s, nn),  # as in imshow: with origin="upper", row 0 is the north edge
            origin="upper",
        )
        # A white halo keeps the black outline legible on the darkest blue as well as on grey.
        outline.set_path_effects([patheffects.withStroke(linewidth=1.8, foreground="white")])
        ax.set_title(f"{day}: settings (of {n}) that flood each cell", fontsize=9)
        ax.set_xlabel("easting (km)")
        ax.grid(False)
    np.atleast_1d(axes)[0].set_ylabel("northing (km)")
    fig.tight_layout(rect=(0, 0.08, 1, 0.97))
    cax = fig.add_axes((0.30, 0.045, 0.40, 0.018))
    bar = fig.colorbar(im, cax=cax, orientation="horizontal", ticks=[1, 5, 10, n])
    bar.set_label(
        f"number of the {n} calibration settings that flood the cell; black line: "
        "flood seen by Sentinel-1; light grey: no setting floods it; dark grey: normal "
        "water",
        fontsize=7.5,
    )
    bar.ax.tick_params(labelsize=7.5)
    fig.text(
        0.995, 0.997, credits.FIGURE_CREDIT, ha="right", va="top", fontsize=6, color=plotting.MUTED
    )
    fig.savefig(FIG / "lokoja_ensemble.png")
    plt.close(fig)


def main() -> int:
    cal = json.loads((FIG / "calibration_grid.json").read_text(encoding="utf-8"))
    runs = [r["run"] for r in cal["table"]]
    best = cal["best"]["run"]
    grid = lokoja.grid(DX)
    result = {"runs": len(runs), "best": best, "dates": {}}
    panels = []
    out_dir = data_dir() / "exports" / "ensemble_360m"
    tags = {
        "LICENCE": credits.LICENCE,
        "CREDITS": " ".join(credits.CREDITS),
        "DISCLAIMER": credits.DISCLAIMER,
    }
    for day in lokoja.S1_FLOOD_DATES:
        stats, share, o = analyse(runs, best, day)
        result["dates"][day] = stats
        geo.write_geotiff(
            out_dir / f"share_of_settings_{day}.tif",
            share.astype(np.float32),
            grid,
            nodata=np.nan,
            tags={
                **tags,
                "CONTENT": f"share of the {len(runs)} calibration settings that flood "
                f"the cell on {day} (0-1; not a calibrated probability)",
            },
        )
        if day in SHOWN:
            panels.append((day, share, o))
        print(
            f"{day}: always {stats['always_km2']:.0f} km2, sometimes "
            f"{stats['sometimes_km2']:.0f} km2; false alarms made by every setting "
            f"{stats['best_false_alarms_in_always_pct']:.0f} %; observed flood that no setting "
            f"floods {stats['observed_in_never_pct']:.1f} %"
        )
    (FIG / "lokoja_ensemble.json").write_text(json.dumps(result, indent=1), encoding="utf-8")
    plotting.setup()
    import matplotlib.pyplot as plt

    figure(plt, panels, len(runs), grid)
    print("wrote figures/lokoja_ensemble.json, figures/lokoja_ensemble.png and", out_dir)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
