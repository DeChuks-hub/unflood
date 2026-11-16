"""Grid-search calibration: discharge multiplier x floodplain roughness multiplier.

Calibrate on the 13 Oct 2022 image (CSI); validate on 25 Oct and 6 Nov, which the choice never
sees. Runs four full-season simulations at a time (sharing the logical cores) and resumes finished ones.

    .venv/Scripts/python scripts/lokoja_calibrate_grid.py --dx 360

Writes figures/calibration_grid.json and figures/calibration_grid.png.
"""

from __future__ import annotations

import argparse
import itertools
import json
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

from ambaliya import lokoja, plotting
from ambaliya.paths import runs_dir

ROOT = Path(__file__).resolve().parents[1]
Q_MULTS = [0.5, 0.6, 0.7, 0.85, 1.0]
FP_MULTS = [0.5, 1.0, 2.0]
CALIBRATION, VALIDATION = "2022-10-13", ["2022-10-25", "2022-11-06"]


def run_name(dx, q, fp):
    return f"grid_{int(dx)}m_q{q:.2f}_fp{fp:.2f}"


def launch(dx, q, fp, threads):
    name = run_name(dx, q, fp)
    if (runs_dir() / name / "h_max.npz").exists():
        return name
    cmd = [
        sys.executable,
        str(ROOT / "scripts" / "lokoja_run.py"),
        "--dx",
        str(dx),
        "--q-mult",
        str(q),
        "--n-mult",
        str(fp),
        "--threads",
        str(threads),
        "--quiet",
        "--name",
        name,
    ]
    with open(runs_dir() / f"{name}.log", "w", encoding="utf-8") as log:
        subprocess.run(cmd, check=True, stdout=log, stderr=subprocess.STDOUT)
    return name


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--dx", type=float, default=360.0)
    p.add_argument("--parallel", type=int, default=4)
    a = p.parse_args(argv)
    combos = list(itertools.product(Q_MULTS, FP_MULTS))
    threads = max(1, (os.cpu_count() or a.parallel) // a.parallel)
    runs_dir().mkdir(parents=True, exist_ok=True)  # the logs go there before any run starts
    lokoja.observations_30m()  # build the shared 30 m caches once, before the parallel runs
    with ThreadPoolExecutor(a.parallel) as pool:
        names = list(pool.map(lambda c: launch(a.dx, c[0], c[1], threads), combos))

    table = []
    for (q, fp), name in zip(combos, names, strict=True):
        man = json.loads((runs_dir() / name / "manifest.json").read_text(encoding="utf-8"))
        table.append(
            {
                "q_mult": q,
                "fp_mult": fp,
                "run": name,
                "scores": {d: man["outputs"][d] for d in man["outputs"]},
            }
        )
    best = max(table, key=lambda r: r["scores"][CALIBRATION]["csi"])
    print(f"calibrated on {CALIBRATION}: best q x{best['q_mult']}, floodplain n x{best['fp_mult']}")
    print("q_mult fp_mult | " + " | ".join(f"CSI {d}" for d in table[0]["scores"]))
    for r in table:
        mark = " <- calibrated" if r is best else ""
        print(
            f"{r['q_mult']:5.2f} {r['fp_mult']:5.2f} | "
            + " | ".join(f"{r['scores'][d]['csi']:.3f}" for d in r["scores"])
            + mark
        )
    out = {
        "dx": a.dx,
        "calibration_date": CALIBRATION,
        "validation_dates": VALIDATION,
        "best": best,
        "table": table,
    }
    (ROOT / "figures").mkdir(exist_ok=True)
    (ROOT / "figures" / "calibration_grid.json").write_text(
        json.dumps(out, indent=1), encoding="utf-8"
    )

    plotting.setup()
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 3, figsize=(12, 3.6), sharey=True)
    for ax, day in zip(axes, [CALIBRATION, *VALIDATION], strict=True):
        grid = np.array(
            [
                [
                    next(r for r in table if r["q_mult"] == q and r["fp_mult"] == fp)["scores"][
                        day
                    ]["csi"]
                    for q in Q_MULTS
                ]
                for fp in FP_MULTS
            ]
        )
        im = ax.imshow(
            grid,
            cmap="Blues",
            vmin=0,
            vmax=max(0.6, float(grid.max())),
            origin="lower",
            aspect="auto",
        )
        for i, fp in enumerate(FP_MULTS):
            for j, q in enumerate(Q_MULTS):
                ax.text(
                    j,
                    i,
                    f"{grid[i, j]:.2f}",
                    ha="center",
                    va="center",
                    fontsize=8,
                    color=plotting.INK if grid[i, j] < 0.45 else "white",
                )
        ax.set_xticks(range(len(Q_MULTS)), [f"{q:g}" for q in Q_MULTS])
        ax.set_yticks(range(len(FP_MULTS)), [f"{f:g}" for f in FP_MULTS])
        ax.set_xlabel("discharge multiplier")
        role = "calibration" if day == CALIBRATION else "validation"
        ax.set_title(f"CSI, {day} ({role})")
        ax.grid(False)
    axes[0].set_ylabel("floodplain roughness multiplier")
    fig.colorbar(im, ax=axes, shrink=0.8, label="CSI")
    fig.savefig(ROOT / "figures" / "calibration_grid.png")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
