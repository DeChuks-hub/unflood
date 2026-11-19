"""Performance: Python vs C++ throughput, and OpenMP strong scaling (static vs dynamic schedule).

    .venv/Scripts/python scripts/benchmark.py            # full (about 5-10 minutes)
    .venv/Scripts/python scripts/benchmark.py --quick    # smaller, for a smoke test

Run it on a quiet laptop (close VS Code and Chrome if you can), plugged in. Each timing is the
median of several repeats. Writes figures/benchmark.json and figures/scaling.png.
"""

from __future__ import annotations

import argparse
import datetime as dt
import json
import os
import platform
import statistics
import time
from pathlib import Path

import numpy as np

from ambaliya import core, plotting
from ambaliya.solver2d import Solver2D

ROOT = Path(__file__).resolve().parents[1]


def dam_break(n):
    y, x = np.mgrid[0:n, 0:n] + 0.5
    r = np.hypot(x - n / 2, y - n / 2)
    bed = 0.2 * np.sin(x / 40.0) * np.cos(y / 30.0)
    h = np.maximum(np.where(r < n / 4, 3.0, 1.0) - bed, 0.0)
    return bed, h


def cell_updates_per_s(solver_factory, steps, repeats):
    times = []
    for _ in range(repeats):
        s = solver_factory()
        s.step()  # warm-up (first-touch memory, OpenMP thread pool)
        t0 = time.perf_counter()
        for _ in range(steps):
            s.step()
        times.append(time.perf_counter() - t0)
    med = statistics.median(times)
    return s.h.size * steps / med, times


def lokoja_skip_dry(dx: float) -> dict | None:
    """Steps per second on the real Lokoja grid with and without skipping dry land (exact)."""
    try:
        from ambaliya import lokoja

        case = lokoja.prepare(dx)
    except (OSError, FileNotFoundError, ImportError) as exc:  # no data on this machine
        print(f"Lokoja skip-dry benchmark skipped: {exc}")
        return None
    rates, states = {}, {}
    for skip in (False, True):
        s = core.CoreSolver2D(
            case.z,
            case.h0,
            dx=dx,
            n=case.manning(),
            boundaries=case.boundaries(),
            schedule="dynamic",
            skip_dry=skip,
        )
        s.run(6 * 3600.0)  # let the water settle in the channel first
        t0, steps0 = time.perf_counter(), s.steps
        s.run(s.t + 3 * 3600.0)
        rates[skip] = (s.steps - steps0) / (time.perf_counter() - t0)
        states[skip] = s.h
    out = {
        "dx": dx,
        "steps_per_s_all_cells": rates[False],
        "steps_per_s_skip_dry": rates[True],
        "speedup": rates[True] / rates[False],
        "identical": bool(np.array_equal(states[False], states[True])),
    }
    print(
        f"Lokoja {dx:.0f} m: {rates[False]:.0f} -> {rates[True]:.0f} steps/s with skipping "
        f"({out['speedup']:.2f}x, identical={out['identical']})"
    )
    return out


def power_source() -> str:
    """ "mains", "battery" or "unknown": laptops run slower on battery, so record it."""
    if os.name == "nt":
        import ctypes

        class Status(ctypes.Structure):
            _fields_ = [
                ("ac", ctypes.c_ubyte),
                ("flag", ctypes.c_ubyte),
                ("percent", ctypes.c_ubyte),
                ("saver", ctypes.c_ubyte),
                ("life", ctypes.c_ulong),
                ("full_life", ctypes.c_ulong),
            ]

        s = Status()
        if ctypes.windll.kernel32.GetSystemPowerStatus(ctypes.byref(s)):
            return {0: "battery", 1: "mains"}.get(s.ac, "unknown")
        return "unknown"
    ac = [p for p in Path("/sys/class/power_supply").glob("A*/online")]
    return ("mains" if ac[0].read_text().strip() == "1" else "battery") if ac else "unknown"


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--quick", action="store_true")
    a = p.parse_args(argv)
    n_big = 512 if a.quick else 1536
    steps = 5 if a.quick else 20
    repeats = 3 if a.quick else 5
    threads_list = [t for t in (1, 2, 4, 6, 8, 10, 12) if t <= os.cpu_count()]
    results = {
        "date": dt.datetime.now().isoformat(timespec="seconds"),
        "machine": {
            "platform": platform.platform(),
            "processor": platform.processor(),
            "logical_cpus": os.cpu_count(),
            "openmp": core.openmp_version(),
            "power": power_source(),
        },
        "grid": n_big,
        "steps": steps,
        "repeats": repeats,
    }

    # Python vs C++ on the same problem (smaller grid: Python is slow).
    n_small = 256 if a.quick else 512
    z, h = dam_break(n_small)
    py_rate, _ = cell_updates_per_s(
        lambda: Solver2D(z, h, dx=1.0, n=0.03), max(steps // 4, 3), max(repeats - 2, 2)
    )
    core.set_num_threads(1)
    cpp1_rate, _ = cell_updates_per_s(
        lambda: core.CoreSolver2D(z, h, dx=1.0, n=0.03), steps, repeats
    )
    core.set_num_threads(core.max_threads_default())
    cppn_rate, _ = cell_updates_per_s(
        lambda: core.CoreSolver2D(z, h, dx=1.0, n=0.03, schedule="dynamic"), steps, repeats
    )
    results["python_vs_cpp"] = {
        "grid": n_small,
        "python": py_rate,
        "cpp_1_thread": cpp1_rate,
        f"cpp_{core.max_threads_default()}_threads": cppn_rate,
    }
    print(
        f"{n_small}^2 cells: Python {py_rate / 1e6:.2f}, C++ 1 thread {cpp1_rate / 1e6:.1f}, "
        f"C++ {core.max_threads_default()} threads {cppn_rate / 1e6:.1f} M cell-updates/s"
    )

    # Strong scaling: same problem, more threads.
    z, h = dam_break(n_big)
    scaling = {}
    for schedule in ("static", "dynamic"):
        scaling[schedule] = {}
        for t in threads_list:
            core.set_num_threads(t)
            rate, times = cell_updates_per_s(
                lambda sch=schedule: core.CoreSolver2D(z, h, dx=1.0, n=0.03, schedule=sch),
                steps,
                repeats,
            )
            scaling[schedule][t] = {"rate": rate, "times": times}
            print(f"{schedule:7s} {t:2d} threads: {rate / 1e6:7.1f} M cell-updates/s", flush=True)
    core.set_num_threads(core.max_threads_default())
    results["scaling"] = scaling
    results["lokoja_skip_dry"] = lokoja_skip_dry(180.0)
    (ROOT / "figures").mkdir(exist_ok=True)
    (ROOT / "figures" / "benchmark.json").write_text(
        json.dumps(results, indent=1), encoding="utf-8"
    )

    plotting.setup()
    import matplotlib.pyplot as plt

    fig, (a1, a2) = plt.subplots(1, 2, figsize=(10, 3.8))
    for k, schedule in enumerate(("static", "dynamic")):
        ts = sorted(scaling[schedule])
        rates = [scaling[schedule][t]["rate"] / 1e6 for t in ts]
        base = scaling[schedule][1]["rate"]
        a1.plot(ts, rates, marker="o", ms=6, color=plotting.SERIES[k], label=schedule)
        a2.plot(
            ts,
            [scaling[schedule][t]["rate"] / base for t in ts],
            marker="o",
            ms=6,
            color=plotting.SERIES[k],
            label=schedule,
        )
    a2.plot(threads_list, threads_list, color=plotting.MUTED, ls=":", lw=1, label="ideal")
    a1.set_xlabel("OpenMP threads")
    a1.set_ylabel("million cell-updates per second")
    a1.set_title(f"Throughput, {n_big} x {n_big} grid")
    a2.set_xlabel("OpenMP threads")
    a2.set_ylabel("speed-up over 1 thread")
    a2.set_title("Strong scaling (2 fast + 8 efficient cores)")
    a1.legend()
    a2.legend()
    fig.tight_layout()
    fig.savefig(ROOT / "figures" / "scaling.png")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
