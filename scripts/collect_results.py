"""Gather every number quoted in the README and the report into figures/results.json.

    .venv/Scripts/python scripts/collect_results.py

Sources: the JSON files written by the other scripts (figures/*.json), the run manifests under
runs/ (scores, timings), the download log, and a few facts with their citations. Each entry is
{"value": ..., "source": ...}. tests/test_claims.py checks every annotated number in README.md
and report/report.html against this file, so never edit it by hand: rerun this script.
"""

from __future__ import annotations

import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
FIG = ROOT / "figures"

RUNS = {  # configuration -> run folder (runs/), as quoted in the README and the report
    "as_set_up": "grid_360m_q1.00_fp1.00",
    "bed_inverted": "lokoja_360m_fabdem_nc0.030_fp1.00_bedcal",
    "glo30": "dem_glo30_360m_q1.00_fp1.00",
}

FACTS = {  # quoted facts from outside this project, with their sources
    "nema.deaths": (662, "NEMA year-end figures for the 2022 floods (reported January 2023)"),
    "nema.displaced_million": (2.43, "NEMA: 2,430,445 people displaced (reported January 2023)"),
}


def load(name: str):
    path = FIG / name
    return json.loads(path.read_text(encoding="utf-8")) if path.exists() else None


def main() -> int:
    from ambaliya import lokoja
    from ambaliya.constants import CFL_1D, CFL_2D
    from ambaliya.paths import raw_dir, runs_dir

    out: dict[str, dict] = {}

    def put(key, value, source):
        out[key] = {"value": value, "source": source}

    for key, (value, source) in FACTS.items():
        put(key, value, source)

    # --- verification -----------------------------------------------------------------------
    ver = load("verification.json")
    names = {
        "stoker": "Stoker (wet bed)",
        "ritter": "Ritter (dry bed)",
        "bump": "Bump (smooth, steady)",
        "thacker": "Thacker bowl (2D, wet/dry)",
    }
    for short, name in names.items():
        put(f"verify.order.{short}", ver[name]["order"][-1], "figures/verification.json")
    orders_dam = ver["Stoker (wet bed)"]["order"] + ver["Ritter (dry bed)"]["order"]
    put("verify.order.dam_min", min(orders_dam), "figures/verification.json")
    put("verify.order.dam_max", max(orders_dam), "figures/verification.json")
    put(
        "verify.thacker_mass_change",
        max(ver["Thacker bowl (2D, wet/dry)"]["relative_mass_change"].values()),
        "figures/verification.json",
    )
    chk = load("verification_checks.json")
    for k, v in chk.items():
        put(f"verify.{k}", v, "figures/verification_checks.json")
    put(
        "verify.lake_max_speed",
        max(chk["lake_at_rest_1d_max_speed"], chk["lake_at_rest_2d_max_speed"]),
        "figures/verification_checks.json",
    )
    put(
        "verify.mass_max_change",
        max(chk["closed_box_1d_relative_mass_change"], chk["closed_box_2d_relative_mass_change"]),
        "figures/verification_checks.json",
    )
    put(
        "verify.normal_depth_error_pct",
        100 * chk["normal_depth_relative_error"],
        "figures/verification_checks.json",
    )
    put(
        "verify.open_outflow_error_pct",
        100 * chk["open_outflow_relative_error"],
        "figures/verification_checks.json",
    )
    put(
        "verify.backwater_length_km",
        chk["backwater_length_m"] / 1000,
        "figures/verification_checks.json",
    )
    # The isolated wet cell (docs/decisions.md): a dry-bed front sends (2/3) c h through each
    # face; with cell speeds dt = CFL dx / c, with face speeds dt = CFL dx / (2 c).
    put("cfl.cfl_1d", CFL_1D, "src/ambaliya/constants.py")
    put("cfl.cfl_2d", CFL_2D, "src/ambaliya/constants.py")
    put("cfl.isolated_cell_loss_cell_speeds", 4 * (2 / 3) * CFL_2D, "decisions.md, 15 Nov")
    put("cfl.isolated_cell_loss_face_speeds", 4 * (2 / 3) * CFL_2D / 2, "decisions.md, 15 Nov")

    ori = load("channel_orientation.json")
    if ori:
        one = ori["one_cell"]
        put(
            "channel.one_cell_aligned_depth",
            one["aligned"]["model_depth"],
            "figures/channel_orientation.json",
        )
        put(
            "channel.one_cell_normal_depth",
            one["aligned"]["normal_depth"],
            "figures/channel_orientation.json",
        )
        put(
            "channel.one_cell_staircase_depth",
            one["diagonal"]["model_depth"],
            "figures/channel_orientation.json",
        )
        put(
            "channel.one_cell_staircase_extra_pct",
            100 * one["diagonal"]["extra_depth_fraction"],
            "figures/channel_orientation.json",
        )

    # --- the Lokoja case ------------------------------------------------------------------------
    g = lokoja.base_grid()
    put("domain.width_km", g.nx * g.dx / 1000, "src/ambaliya/lokoja.py")
    put("domain.height_km", g.ny * g.dx / 1000, "src/ambaliya/lokoja.py")
    for dx in (360, 180, 90):
        gg = lokoja.grid(dx)
        put(f"grid.cells_{dx}", gg.nx * gg.ny, "src/ambaliya/lokoja.py")
        put(f"grid.dx_{dx}", dx, "src/ambaliya/lokoja.py")
    put("lokoja.channel_min_width_km", lokoja.CHANNEL_MIN_WIDTH / 1000, "src/ambaliya/lokoja.py")
    put("lokoja.normal_water_occurrence_pct", lokoja.PERMANENT_OCCURRENCE, "src/ambaliya/lokoja.py")
    grid_cal = load("calibration_grid.json")
    best = grid_cal["best"]
    RUNS.update(lokoja.calibrated_runs(FIG / "calibration_grid.json"))
    src = "figures/calibration_grid.json"
    put("calibration.q_mult", best["q_mult"], src)
    put("calibration.fp_mult", best["fp_mult"], src)
    peak = [r["scores"][grid_cal["calibration_date"]]["csi"] for r in grid_cal["table"]]
    put("calibration.peak_csi_min", min(peak), src)
    put("calibration.peak_csi_max", max(peak), src)
    put("calibration.runs", len(grid_cal["table"]), src)
    # The runner-up and its gap to the best: how firmly the extent picks one setting.
    best_csi = best["scores"][grid_cal["calibration_date"]]["csi"]
    others = [r for r in grid_cal["table"] if r["run"] != best["run"]]
    second = max(others, key=lambda r: r["scores"][grid_cal["calibration_date"]]["csi"])
    put("calibration.runner_up_q_mult", second["q_mult"], src)
    put("calibration.runner_up_fp_mult", second["fp_mult"], src)
    put(
        "calibration.top_two_csi_gap",
        best_csi - second["scores"][grid_cal["calibration_date"]]["csi"],
        src,
    )
    for name in ("q_mult", "fp_mult"):
        put(f"calibration.{name}_min", min(r[name] for r in grid_cal["table"]), src)
        put(f"calibration.{name}_max", max(r[name] for r in grid_cal["table"]), src)
    for label, run in RUNS.items():
        man_path = runs_dir() / run / "manifest.json"
        if not man_path.exists():
            continue
        man = json.loads(man_path.read_text(encoding="utf-8"))
        src = f"runs/{run}/manifest.json"
        for day, sc in man["outputs"].items():
            for metric in ("csi", "bias", "hit_rate", "false_alarm_ratio"):
                put(f"lokoja.{label}.{day}.{metric}", sc[metric], src)
            put(f"lokoja.{label}.{day}.hit_rate_pct", 100 * sc["hit_rate"], src)
        put(f"lokoja.{label}.wall_minutes", man["wall_seconds"] / 60, src)
        put(f"lokoja.{label}.steps", man["steps"], src)
        put(f"lokoja.{label}.days", man["t"] / 86400, src)
        if label == "as_set_up":
            put("lokoja.burn_depth_m", man["parameters"]["burn"]["depth"], src)
            put("lokoja.n_channel", man["parameters"]["n_channel"], src)
    diag = load("lokoja_diagnosis.json")
    if diag:
        src = "figures/lokoja_diagnosis.json"
        for dx, v in diag["fragmentation"].items():
            put(f"diag.channel_pieces_{dx}", v["satellite_channel_pieces"], src)
        put("diag.overlap_uncorrected", diag["geolocation"]["uncorrected"]["overlap"], src)
        put("diag.overlap_corrected", diag["geolocation"]["terrain_corrected"]["overlap"], src)
        for burn, q in diag["steady_scan"]["matching_q_mult"].items():
            if q is not None:
                put(f"diag.matching_q_pct_burn{burn}", 100 * q, src)
        for run, branches in diag["level_errors"]["errors"].items():
            for branch, e in branches.items():
                for stat in ("median_m", "min_m", "max_m"):
                    put(f"diag.level_error.{run}.{branch}.{stat}", e[stat], src)
        for day, km2 in diag["observed_flood_km2"].items():
            put(f"diag.observed_flood_km2.{day}", km2, src)
    ens = load("lokoja_ensemble.json")
    if ens:
        src = "figures/lokoja_ensemble.json"
        put("ensemble.runs", ens["runs"], src)
        for day, stats in ens["dates"].items():
            for k, v in stats.items():
                if isinstance(v, dict):
                    for b, f in v.items():
                        if f is not None:
                            put(f"ensemble.{day}.observed_given_{b.replace(' ', '_')}_pct", f, src)
                elif v is not None:
                    put(f"ensemble.{day}.{k}", v, src)
    expo = load("lokoja_exposure.json")
    if expo:
        src = "figures/lokoja_exposure.json"
        put("exposure.population_domain", expo["population_domain"], src)
        put("exposure.population_floodable_zone", expo["population_floodable_zone"], src)
        for day, row in expo["dates"].items():
            for k, v in row.items():
                put(f"exposure.{day}.{k}", v, src)
            if row.get("calibrated_360") and row["observed"] > 0:
                put(
                    f"exposure.{day}.model_over_observed",
                    row["calibrated_360"] / row["observed"],
                    src,
                )
    bed = lokoja.cache_dir() / "bed_360m_2022-09-19.json"
    if bed.exists():
        meta = json.loads(bed.read_text(encoding="utf-8"))
        hist, src = meta["history"], "processed/lokoja/bed_360m_2022-09-19.json"
        put("bed.rmse_first_m", hist[0]["rmse_m"], src)
        put("bed.rmse_last_m", hist[-1]["rmse_m"], src)
        put("bed.bias_last_m", hist[-1]["bias_m"], src)
        put("bed.iterations", len(hist), src)
        put("bed.reach_km", meta["reach_km"], src)
        # Inverted bed below the DEM's low-water surface: the burn depth minus each reach's offset.
        man = json.loads((runs_dir() / RUNS["bed_inverted"] / "manifest.json").read_text("utf-8"))
        depth = [man["parameters"]["burn"]["depth"] - o for o in meta["offset_m"]]
        src += " and the bed-inverted run's manifest"
        put("bed.depth_below_surface_median_m", float(sorted(depth)[len(depth) // 2]), src)
        put("bed.depth_below_surface_max_m", max(depth), src)

    # --- performance -----------------------------------------------------------------------------
    bench = load("benchmark.json")
    if bench:
        src = "figures/benchmark.json"
        pv = bench["python_vs_cpp"]
        many = next(k for k in pv if k.startswith("cpp_") and k != "cpp_1_thread")
        put("perf.compare_grid", pv["grid"], src)
        put("perf.python_mcells", pv["python"] / 1e6, src)
        put("perf.cpp_1_mcells", pv["cpp_1_thread"] / 1e6, src)
        put("perf.cpp_n_mcells", pv[many] / 1e6, src)
        put("perf.threads", int(many.split("_")[1]), src)
        put("perf.speedup_1_thread", pv["cpp_1_thread"] / pv["python"], src)
        put("perf.speedup_n_threads", pv[many] / pv["python"], src)
        put("perf.scaling_grid", bench["grid"], src)
        sc = bench["scaling"]
        base = {s: sc[s]["1"]["rate"] for s in sc}
        put(
            "perf.scaling_max_speedup",
            max(v["rate"] / base[s] for s in sc for v in sc[s].values()),
            src,
        )
        put(
            "perf.dynamic_over_static_max_pct",
            max(
                100 * (sc["dynamic"][t]["rate"] / sc["static"][t]["rate"] - 1) for t in sc["static"]
            ),
            src,
        )
        if "lokoja_skip_dry" in bench:
            put("perf.skip_dry_speedup", bench["lokoja_skip_dry"]["speedup"], src)
            put("perf.skip_dry_grid_m", bench["lokoja_skip_dry"]["dx"], src)
        put("perf.logical_cpus", bench["machine"]["logical_cpus"], src)

    # --- data ----------------------------------------------------------------------------------
    raw = [p for p in raw_dir().rglob("*") if p.is_file()]
    if raw:
        put(
            "data.raw_gb",
            sum(p.stat().st_size for p in raw) / 1e9,
            "raw/ (every downloaded file, measured on disk)",
        )

    for k, v in out.items():
        if isinstance(v["value"], float) and not math.isfinite(v["value"]):
            raise ValueError(f"{k} is not finite")
    (FIG / "results.json").write_text(json.dumps(out, indent=1, sort_keys=True), encoding="utf-8")
    print(f"wrote figures/results.json with {len(out)} entries")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
