"""Verification figures and the convergence study (regenerates figures/ and docs/verification.md).

    .venv/Scripts/python scripts/verify.py

1D runs use the Python reference; the 2D Thacker runs use the C++ core when it is built (it is
bitwise identical to the Python solver, which the test suite checks) because it is faster.
"""

from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path

import numpy as np

from ambaliya import analytic, core, plotting
from ambaliya.boundaries import Discharge, Stage
from ambaliya.solver1d import Solver1D
from ambaliya.solver2d import Solver2D

ROOT = Path(__file__).resolve().parents[1]
FIG = ROOT / "figures"


def centres(n, length, x0=0.0):
    dx = length / n
    return x0 + (np.arange(n) + 0.5) * dx, dx


def dam_break(n, h_r):
    x, dx = centres(n, 100.0, -50.0)
    s = Solver1D(np.zeros(n), np.where(x < 0, 2.0, h_r), dx=dx)
    s.run(5.0)
    exact = analytic.stoker(x, 5.0, 2.0, h_r)[0] if h_r > 0 else analytic.ritter(x, 5.0, 2.0)[0]
    return x, s.h, exact, float(np.abs(s.h - exact).sum() * dx / 100.0)


def bump(n):
    x, dx = centres(n, 25.0)
    z = analytic.bump_bed(x)
    s = Solver1D(z, np.maximum(2.0 - z, 0), dx=dx, left=Discharge(4.42), right=Stage(2.0))
    s.run(300.0)
    return float(np.abs(s.h - analytic.subcritical_bump(x)).sum() * dx / 25.0)


def thacker(n, t_frac=1.0):
    th = analytic.ThackerPlanar()
    dx = th.length / n
    y, x = (np.mgrid[0:n, 0:n] + 0.5) * dx
    h0, u0, v0 = th.solution(x, y, 0.0)
    solver = core.CoreSolver2D if core.available() else Solver2D
    s = solver(th.bed(x, y), h0, h0 * u0, h0 * v0, dx=dx)
    v0_ = s.volume()
    s.run(th.period * t_frac)
    exact = th.solution(x, y, th.period * t_frac)[0]
    err = float(np.abs(s.h - exact).sum() * dx * dx / th.length**2)
    return x, y, s.h, exact, err, abs(s.volume() - v0_) / v0_


def order(errors: dict[int, float]) -> list[float]:
    ns = sorted(errors)
    return [math.log2(errors[a] / errors[b]) for a, b in itertools.pairwise(ns)]


def bumpy_1d(x):
    return 0.6 * np.exp(-((x - 3.0) ** 2) / 0.3) + 0.25 * np.sin(2.0 * x) + 0.3


def bumpy_2d(x, y):
    return 0.6 * np.exp(-((x - 3) ** 2 + (y - 3) ** 2) / 0.5) + 0.3 * np.sin(x) * np.cos(y) + 0.2


def scalar_checks() -> dict:
    """The single numbers quoted in the README and the report (same set-ups as the tests)."""
    from ambaliya.boundaries import NormalDepth

    out = {}
    # Lake at rest over a bumpy bed with dry islands.
    x, dx = centres(200, 10.0)
    z = bumpy_1d(x)
    s = Solver1D(z, analytic.lake_at_rest(z, 0.6), dx=dx)
    for _ in range(2000):
        s.step(dt_max=0.01)
    out["lake_at_rest_1d_max_speed"] = float(np.abs(s.u).max())
    y2, x2 = (np.mgrid[0:60, 0:80] + 0.5) * 0.1
    z2 = bumpy_2d(x2, y2)
    s2 = Solver2D(z2, analytic.lake_at_rest(z2, 0.5), dx=0.1)
    for _ in range(500):
        s2.step(dt_max=0.01)
    out["lake_at_rest_2d_max_speed"] = float(max(np.abs(s2.u).max(), np.abs(s2.v).max()))
    # Mass in a closed box with wet/dry fronts and friction.
    h = np.where(x < 4.0, np.maximum(0.0, 1.4 - z), 0.0)
    s = Solver1D(z, h, dx=dx, n=0.02)
    v0 = s.volume()
    s.run(20.0)
    out["closed_box_1d_relative_mass_change"] = abs(s.volume() - v0) / v0
    y2, x2 = (np.mgrid[0:40, 0:50] + 0.5) * 0.1
    z2 = bumpy_2d(x2, y2)
    s2 = Solver2D(z2, np.where(x2 < 2.0, np.maximum(0.0, 1.0 - z2), 0.0), dx=0.1, n=0.02)
    v0 = s2.volume()
    s2.run(3.0)
    out["closed_box_2d_relative_mass_change"] = abs(s2.volume() - v0) / v0
    # Uniform flow on a slope: the normal-depth outflow vs a zero-gradient one.
    slope, n_man, q = 1e-3, 0.03, 2.0
    h_n = (n_man * q / math.sqrt(slope)) ** 0.6
    x, dx = centres(100, 2000.0)
    s = Solver1D(
        (2000.0 - x) * slope,
        np.full(100, 0.5 * h_n),
        dx=dx,
        n=n_man,
        left=Discharge(q),
        right=NormalDepth(slope),
    )
    s.run(12000.0)
    out["normal_depth_relative_error"] = float(np.abs(s.h - h_n).max() / h_n)
    out["normal_depth_dx_m"] = dx
    x, dx = centres(200, 2000.0)
    s = Solver1D(
        (2000.0 - x) * slope,
        np.full(200, h_n),
        np.full(200, q),
        dx=dx,
        n=n_man,
        left=Discharge(q),
        right="open",
    )
    s.run(3000.0)
    mid = slice(50, 150)
    out["open_outflow_relative_error"] = float(np.abs(s.h[mid] - h_n).max() / h_n)
    out["backwater_length_m"] = h_n / slope
    # The Ritter dry front: how far the 1 cm contour trails the exact one.
    for n in (800, 1600):
        x, dx = centres(n, 100.0, -50.0)
        s = Solver1D(np.zeros(n), np.where(x < 0, 2.0, 0.0), dx=dx)
        s.run(5.0)
        exact, _ = analytic.ritter(x, 5.0, 2.0)
        out[f"ritter_front_lag_1cm_{n}_cells_m"] = float(
            x[exact > 1e-2].max() - x[s.h > 1e-2].max()
        )
    return out


def main() -> int:
    plotting.setup()
    import matplotlib.pyplot as plt

    FIG.mkdir(exist_ok=True)
    t0 = time.perf_counter()
    results = {}

    # --- 1D dam breaks against Stoker and Ritter ------------------------------------
    fig, axes = plt.subplots(1, 2, figsize=(10, 3.6), sharey=True)
    for ax, (name, h_r) in zip(
        axes, [("Stoker (wet bed)", 0.5), ("Ritter (dry bed)", 0.0)], strict=True
    ):
        errs = {}
        for n in (100, 200, 400, 800, 1600, 3200):
            x, h, exact, e = dam_break(n, h_r)
            errs[n] = e
            if n == 200:
                ax.plot(x, h, color=plotting.SERIES[1], lw=1.4, label="200 cells")
            if n == 1600:
                ax.plot(x, h, color=plotting.SERIES[0], lw=1.4, label="1600 cells")
                ax.plot(x, exact, color=plotting.INK, lw=1.0, ls="--", label="exact")
        results[name] = {"l1": errs, "order": order(errs)}
        ax.set_title(f"{name}, t = 5 s")
        ax.set_xlabel("x (m)")
        ax.set_xlim(-30, 50)
    axes[0].set_ylabel("depth h (m)")
    axes[0].legend(loc="lower left")
    fig.tight_layout()
    fig.savefig(FIG / "dambreak_1d.png")
    plt.close(fig)

    # --- smooth steady flow over a bump ------------------------------------------------
    errs = {n: bump(n) for n in (25, 50, 100, 200, 400)}
    results["Bump (smooth, steady)"] = {"l1": errs, "order": order(errs)}

    # --- 2D Thacker bowl ------------------------------------------------------------------
    errs, mass = {}, {}
    for n in (25, 50, 100, 200):
        _, _, _, _, e, m = thacker(n)
        errs[n], mass[n] = e, m
    results["Thacker bowl (2D, wet/dry)"] = {
        "l1": errs,
        "order": order(errs),
        "relative_mass_change": mass,
    }

    # --- convergence plot ----------------------------------------------------------------
    fig, ax = plt.subplots(figsize=(6.4, 4.4))
    markers = ["o", "s", "^", "D"]
    for k, (name, r) in enumerate(results.items()):
        ns = sorted(r["l1"])
        ax.loglog(ns, [r["l1"][n] for n in ns], marker=markers[k], ms=6, color=plotting.SERIES[k])
        ax.annotate(
            f"{name.split(' (')[0]}: {r['order'][-1]:.2f}",
            (ns[-1], r["l1"][ns[-1]]),
            xytext=(6, 0),
            textcoords="offset points",
            va="center",
            fontsize=8.5,
            color=plotting.INK_2,
        )
    ref_n = np.array([100, 3200])
    ax.loglog(ref_n, 0.06 * (ref_n / 100.0) ** -1.0, color=plotting.MUTED, lw=0.9, ls=":")
    ax.annotate(
        "slope -1",
        (3200, 0.06 / 32),
        xytext=(4, 0),
        textcoords="offset points",
        fontsize=8,
        color=plotting.MUTED,
        va="center",
    )
    ax.set_xlabel("cells per dimension")
    ax.set_ylabel("L1 error in depth (m)")
    ax.set_title("Convergence under grid refinement (label: observed order)")
    ax.set_xlim(right=3200 * 8)
    fig.tight_layout()
    fig.savefig(FIG / "convergence.png")
    plt.close(fig)

    # --- Thacker snapshot -------------------------------------------------------------------
    x, y, h, exact, e, _ = thacker(100, t_frac=0.5)
    th = analytic.ThackerPlanar()
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(10, 4.2), gridspec_kw={"width_ratios": [1, 1.4]})
    im = a1.imshow(
        np.where(h > 1e-3, h, np.nan),
        origin="lower",
        cmap="Blues",
        extent=(0, th.length, 0, th.length),
        vmin=0,
        vmax=h.max(),
    )
    a1.contour(x, y, exact, levels=[1e-4], colors=[plotting.INK], linewidths=1.0, linestyles="--")
    a1.set_title("Depth > 1 mm at half a period (dashed: exact shoreline)")
    a1.set_xlabel("x (m)")
    a1.set_ylabel("y (m)")
    a1.grid(False)
    plt.colorbar(im, ax=a1, label="h (m)", shrink=0.85)
    j = h.shape[0] // 2
    a2.plot(
        x[j],
        exact[j] + th.bed(x[j], y[j]),
        color=plotting.INK,
        lw=1.0,
        ls="--",
        label="exact surface",
    )
    a2.plot(
        x[j],
        np.where(h[j] > 1e-3, h[j] + th.bed(x[j], y[j]), np.nan),
        color=plotting.SERIES[0],
        label="numerical (100 x 100)",
    )
    a2.plot(x[j], th.bed(x[j], y[j]), color=plotting.MUTED, lw=1.0, label="bed")
    a2.set_ylim(-0.12, 0.08)
    a2.set_xlabel("x (m) along y = 2 m")
    a2.set_ylabel("elevation (m)")
    a2.set_title("Cross-section: moving wet/dry fronts")
    a2.legend(loc="upper center")
    fig.tight_layout()
    fig.savefig(FIG / "thacker_2d.png")
    plt.close(fig)

    # --- summary ------------------------------------------------------------------------------
    (FIG / "verification.json").write_text(json.dumps(results, indent=1), encoding="utf-8")
    checks = scalar_checks()
    (FIG / "verification_checks.json").write_text(json.dumps(checks, indent=1), encoding="utf-8")
    lines = [
        "# Verification results",
        "",
        "Generated by `scripts/verify.py`; do not edit by hand. L1 error of the depth (m).",
        "",
        "| Case | Cells | L1 error | Observed order |",
        "|---|---|---|---|",
    ]
    for name, r in results.items():
        ns = sorted(r["l1"])
        orders = ["-", *[f"{o:.2f}" for o in r["order"]]]
        for n, o in zip(ns, orders, strict=True):
            lines.append(f"| {name} | {n} | {r['l1'][n]:.3e} | {o} |")
    m = results["Thacker bowl (2D, wet/dry)"]["relative_mass_change"]
    lines += [
        "",
        f"Thacker relative mass change after one period: max {max(m.values()):.1e}.",
        f"Wall time: {time.perf_counter() - t0:.0f} s.",
    ]
    (ROOT / "docs" / "verification.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
