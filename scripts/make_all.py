"""Regenerate every figure, table and the report from the raw data, in order.

    .venv/Scripts/python scripts/make_all.py            # everything (about 2 hours)
    .venv/Scripts/python scripts/make_all.py --skip-runs  # figures from existing runs only

Steps: verification figures; the Lokoja observation maps; the calibration grid (15 seasons at
360 m); the bed inversion; the Lokoja figures; the benchmark; the PDF report. Downloads are
not repeated here (see docs/SETUP.md, step 3).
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
    a = p.parse_args(argv)
    step("scripts/verify.py")
    if not a.skip_runs:
        step("scripts/lokoja_calibrate_grid.py", "--dx", "360")
        step("scripts/lokoja_calibrate.py", "--dx", "360", "--iterations", "6")
        step("scripts/lokoja_run.py", "--dx", "360", "--bed", "bed_360m_2022-09-19.npz")
    best = json.loads((ROOT / "figures" / "calibration_grid.json").read_text(encoding="utf-8"))
    step("scripts/lokoja_figures.py", "--run", best["best"]["run"], "--dx", "360")
    step("scripts/benchmark.py")
    step("scripts/build_report.py")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
