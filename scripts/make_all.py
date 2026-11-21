"""Regenerate every figure, every quoted number and the report from the downloaded data.

    .venv/Scripts/python scripts/make_all.py                  # everything except the benchmark
    .venv/Scripts/python scripts/make_all.py --skip-runs      # reuse the model runs already on disk
    .venv/Scripts/python scripts/make_all.py --with-benchmark # also the timings (quiet laptop!)
    .venv/Scripts/python scripts/make_all.py --with-90m       # also the 90 m season (~2 hours)

Order: verification; channel experiments; the Lokoja runs (calibration grid, bed inversion and
its season, GLO-30, 180 m); the diagnosis; the Lokoja figures; (benchmark); results.json; the
PDF report. Runs that already finished are reused, so an interrupted call can simply be
repeated. Downloads are not repeated here (docs/SETUP.md, step 3).
"""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PY = sys.executable


def step(*args: str) -> None:
    print(f"\n=== {' '.join(args)}", flush=True)
    subprocess.run([PY, *args], check=True, cwd=ROOT)


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--skip-runs", action="store_true", help="reuse existing model runs")
    p.add_argument("--with-benchmark", action="store_true", help="rerun the timings")
    p.add_argument("--with-90m", action="store_true", help="also run the 90 m season")
    a = p.parse_args(argv)
    step("scripts/verify.py")
    step("scripts/channel_orientation.py")
    if not a.skip_runs:
        step("scripts/lokoja_calibrate_grid.py", "--dx", "360")
        step("scripts/lokoja_calibrate.py", "--dx", "360", "--iterations", "6")
        step("scripts/lokoja_run.py", "--dx", "360", "--bed", "bed_360m_2022-09-19.npz", "--quiet")
        step(
            "scripts/lokoja_run.py",
            "--dx",
            "360",
            "--dem",
            "glo30",
            "--quiet",
            "--name",
            "dem_glo30_360m_q1.00_fp1.00",
        )
    best = json.loads((ROOT / "figures" / "calibration_grid.json").read_text(encoding="utf-8"))
    q, fp = best["best"]["q_mult"], best["best"]["fp_mult"]
    if not a.skip_runs:
        step(
            "scripts/lokoja_run.py",
            "--dx",
            "180",
            "--q-mult",
            str(q),
            "--n-mult",
            str(fp),
            "--quiet",
            "--name",
            f"calibrated_180m_q{q:.2f}_fp{fp:.2f}",
        )
        if a.with_90m:
            step(
                "scripts/lokoja_run.py",
                "--dx",
                "90",
                "--q-mult",
                str(q),
                "--n-mult",
                str(fp),
                "--quiet",
                "--name",
                f"calibrated_90m_q{q:.2f}_fp{fp:.2f}",
            )
    step("scripts/lokoja_diagnosis.py")
    step(
        "scripts/lokoja_figures.py",
        "--run",
        best["best"]["run"],
        "--dx",
        "360",
        "--compare",
        "uncalibrated=grid_360m_q1.00_fp1.00",
        "bed from 19 Sep waterline=lokoja_360m_fabdem_nc0.030_fp1.00_bedcal",
        f"calibrated (q {q:g}, floodplain n {fp:g})={best['best']['run']}",
    )
    step("scripts/lokoja_ensemble.py")
    step("scripts/lokoja_exposure.py")
    step("scripts/export_maps.py")  # GIS files of the calibrated run, under <data>/exports
    if a.with_90m:
        step("scripts/export_maps.py", "--run", f"calibrated_90m_q{q:.2f}_fp{fp:.2f}")
    if a.with_benchmark:
        step("scripts/benchmark.py")
    step("scripts/collect_results.py")
    step("scripts/build_report.py")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
