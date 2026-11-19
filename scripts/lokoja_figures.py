"""Figures for the Lokoja case (README and report).

    .venv/Scripts/python scripts/lokoja_figures.py --run grid_360m_q0.70_fp1.00 --dx 360

Writes figures/lokoja_hydrographs.png, figures/lokoja_observation.png,
figures/lokoja_validation.png and figures/lokoja_levels.png.
"""

from __future__ import annotations

import argparse
import datetime as dt
import json
from pathlib import Path

import numpy as np

from ambaliya import calibrate, credits, lokoja, metrics, plotting
from ambaliya.data import geoglows
from ambaliya.paths import runs_dir

ROOT = Path(__file__).resolve().parents[1]
FIG = ROOT / "figures"


def credit(fig, text: str = credits.FIGURE_CREDIT, top: bool = False) -> None:
    """The data credit the providers ask for, small, in a corner of the figure."""
    y, va = (0.997, "top") if top else (0.004, "bottom")
    fig.text(0.995, y, text, ha="right", va=va, fontsize=6, color=plotting.MUTED)


def hydrographs(plt):
    fig, ax = plt.subplots(figsize=(8, 3.4))
    for k, (name, label) in enumerate(
        (
            ("niger_upstream", "Niger above Lokoja"),
            ("benue_upstream", "Benue above Lokoja"),
            ("niger_downstream", "Niger below the confluence"),
        )
    ):
        d, q = geoglows.read_csv(geoglows.find_csv(geoglows.reach(name)))
        m = (d >= np.datetime64("2022-08-01")) & (d <= np.datetime64("2022-11-30"))
        ax.plot(
            d[m].astype("datetime64[D]").astype(dt.date),
            q[m] / 1000,
            color=plotting.SERIES[k],
            label=label,
        )
    for day in lokoja.S1_FLOOD_DATES:
        ax.axvline(dt.date.fromisoformat(day), color=plotting.MUTED, lw=0.8, ls=":")
    ax.text(
        dt.date(2022, 10, 13),
        ax.get_ylim()[1] * 0.97,
        " Sentinel-1 images",
        fontsize=8,
        color=plotting.INK_2,
        va="top",
    )
    ax.set_ylabel("discharge (1000 m$^3$/s)")
    ax.set_title("Inflows, 2022 (GEOGloWS v2 retrospective)")
    ax.legend(loc="upper left", fontsize=8)
    fig.autofmt_xdate()
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    credit(fig, "Contains information from the GEOGloWS ECMWF Streamflow Service (CC BY 4.0)")
    fig.savefig(FIG / "lokoja_hydrographs.png")
    plt.close(fig)


def observation(plt):
    obs = lokoja.observations_30m()["arrays"]
    g = lokoja.grid(30)
    w, s, e, n = (v / 1000 for v in g.bounds)
    fig, axes = plt.subplots(1, 3, figsize=(12, 5.6), sharey=True)
    for ax, key, title in (
        (axes[0], "20220215", "15 Feb 2022 (dry season)"),
        (axes[1], "20221013", "13 Oct 2022 (near the peak)"),
    ):
        ax.imshow(obs[f"db_{key}"], cmap="gray", vmin=-25, vmax=0, extent=(w, e, s, n))
        ax.set_title(f"Sentinel-1 VV backscatter, {title}", fontsize=9)
        ax.grid(False)
    img = np.full(obs["permanent"].shape + (3,), 1.0)
    img[obs["region"]] = (0.94, 0.94, 0.93)
    img[obs["flood_20221013"]] = (0.165, 0.471, 0.839)
    img[obs["permanent"]] = (0.804, 0.886, 0.984)
    axes[2].imshow(img, extent=(w, e, s, n))
    axes[2].set_title("Observed flood, 13 Oct (blue); normal water (pale)", fontsize=9)
    axes[2].grid(False)
    for ax in axes:
        ax.set_xlabel("easting (km, UTM 32N)")
    axes[0].set_ylabel("northing (km)")
    fig.tight_layout(rect=(0, 0, 1, 0.965))
    credit(fig, top=True)
    fig.savefig(FIG / "lokoja_observation.png")
    plt.close(fig)


def validation(plt, run, dx, days=("2022-10-13", "2022-10-25")):
    case = lokoja.prepare(dx)
    g = case.grid
    w, s, e, n = (v / 1000 for v in g.bounds)
    fig, axes = plt.subplots(1, len(days), figsize=(5.2 * len(days), 6), sharey=True)
    man = json.loads((runs_dir() / run / "manifest.json").read_text(encoding="utf-8"))
    for ax, day in zip(np.atleast_1d(axes), days, strict=True):
        h = np.load(runs_dir() / run / f"depth_{day}.npz")["h"]
        o = lokoja.observed_on_grid(dx, day)
        sim = (h > lokoja.FLOODED_DEPTH) & ~o["permanent"]
        cat = metrics.category_map(sim, o["flooded"], o["valid"])
        img = np.full(cat.shape + (3,), 1.0)
        img[o["valid"]] = (0.94, 0.94, 0.93)
        for value, colour in (
            (metrics.HIT, plotting.HIT),
            (metrics.MISS, plotting.MISS),
            (metrics.FALSE_ALARM, plotting.FALSE_ALARM),
        ):
            rgb = tuple(int(colour[i : i + 2], 16) / 255 for i in (1, 3, 5))
            img[cat == value] = rgb
        img[o["permanent"]] = (0.804, 0.886, 0.984)
        ax.imshow(img, extent=(w, e, s, n), interpolation="nearest")
        sc = man["outputs"][day]
        ax.set_title(
            f"{day}: CSI {sc['csi']:.2f}, hit rate {sc['hit_rate']:.2f}, bias {sc['bias']:.2f}",
            fontsize=9,
        )
        ax.set_xlabel("easting (km)")
        ax.grid(False)
    np.atleast_1d(axes)[0].set_ylabel("northing (km)")
    from matplotlib.patches import Patch

    handles = [
        Patch(color=plotting.HIT, label="hit"),
        Patch(color=plotting.MISS, label="miss"),
        Patch(color=plotting.FALSE_ALARM, label="false alarm"),
        Patch(color="#cde2fb", label="normal water (not scored)"),
    ]
    fig.legend(handles=handles, loc="lower center", ncol=4, fontsize=8)
    fig.tight_layout(rect=(0, 0.05, 1, 0.97))
    credit(fig, top=True)
    fig.savefig(FIG / "lokoja_validation.png")
    plt.close(fig)


def levels(plt, dx, runs: dict[str, str], day="2022-10-13"):
    case = lokoja.prepare(dx)
    reaches = calibrate.build_reaches(case, 5000.0)
    obs = calibrate.observed_levels(case, reaches, day)
    fig, axes = plt.subplots(1, 3, figsize=(12, 3.6), sharey=True)
    for ax, branch, title in zip(
        axes,
        ("niger", "benue", "main"),
        ("Niger above the confluence", "Benue above the confluence", "Niger below the confluence"),
        strict=True,
    ):
        idx = sorted(
            (k for k in range(len(reaches.names)) if reaches.branch[k] == branch),
            key=lambda k: reaches.distance_km[k],
        )
        km = reaches.distance_km[idx]
        ax.plot(
            km, obs[idx], marker="o", ms=5, color=plotting.INK, lw=1.0, label="observed (waterline)"
        )
        for k, (label, run) in enumerate(runs.items()):
            h = np.load(runs_dir() / run / f"depth_{day}.npz")["h"]
            z = case.z
            bed_file = json.loads((runs_dir() / run / "manifest.json").read_text(encoding="utf-8"))[
                "parameters"
            ].get("bed")
            if bed_file:
                z = np.load(lokoja.cache_dir() / bed_file)["z"]
            mod = calibrate.model_levels(case, reaches, h, z)
            ax.plot(km, mod[idx], marker="s", ms=4, color=plotting.SERIES[k], label=label)
        ax.set_title(title, fontsize=10)
        ax.set_xlabel("distance above the outlet (km)")
    axes[0].set_ylabel("water level (m)")
    axes[0].legend(fontsize=8)
    fig.suptitle(f"River water level along the rivers, {day}", fontsize=11)
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    credit(fig)
    fig.savefig(FIG / "lokoja_levels.png")
    plt.close(fig)


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--run", required=True, help="run folder to map")
    p.add_argument("--dx", type=float, default=360.0)
    p.add_argument(
        "--compare", nargs="*", default=[], help="label=run pairs for the water-level profile"
    )
    a = p.parse_args(argv)
    plotting.setup()
    import matplotlib.pyplot as plt

    FIG.mkdir(exist_ok=True)
    hydrographs(plt)
    observation(plt)
    validation(plt, a.run, a.dx)
    runs = dict(item.split("=", 1) for item in a.compare) or {"model": a.run}
    levels(plt, a.dx, runs)
    print("figures written to", FIG)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
