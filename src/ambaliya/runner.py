"""Run a solver to a schedule of outputs, with checkpoints so long runs survive a crash.

The laptop this was built on sleeps at night and has hung after waking, so a long run saves
its state every few minutes (wall clock) and, when started again with the same run folder,
resumes from the last checkpoint. Stops happen at fixed simulated times (every report
interval and every output time), so a resumed run takes exactly the same time steps as an
uninterrupted one (tests/test_runner.py checks this bitwise).

Every run folder gets a manifest.json: parameters, input-file hashes, software versions,
timings, and the outputs written.
"""

from __future__ import annotations

import datetime as dt
import json
import math
import platform
import time
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

import ambaliya


@dataclass
class Schedule:
    t_end: float  # simulated seconds
    outputs: dict[str, float] = field(default_factory=dict)  # label -> simulated time
    report_every: float = 86400.0  # simulated seconds between log lines and possible checkpoints
    checkpoint_every: float = 300.0  # wall-clock seconds between checkpoints

    def stops(self) -> list[float]:
        n = math.floor(self.t_end / self.report_every)
        stops = {k * self.report_every for k in range(1, n + 1)}
        stops |= {t for t in self.outputs.values() if 0 < t <= self.t_end}
        stops.add(self.t_end)
        return sorted(stops)


def software_versions() -> dict:
    import numpy

    from ambaliya import core

    info = {
        "ambaliya": ambaliya.__version__,
        "python": platform.python_version(),
        "numpy": numpy.__version__,
        "platform": platform.platform(),
        "processor": platform.processor(),
        "cpp_core": core.available(),
    }
    if core.available():
        info["openmp"] = core.openmp_version()
        info["threads"] = core.max_threads()
    return info


def get_state(solver) -> dict:
    if hasattr(solver, "get_state"):
        return solver.get_state()
    raise TypeError("solver has no get_state()")


def run(
    solver,
    schedule: Schedule,
    run_dir: Path,
    manifest: dict | None = None,
    on_output=None,
    log=print,
) -> dict:
    """Advance ``solver`` through ``schedule``, writing outputs and checkpoints to run_dir.

    ``on_output(label, solver)`` is called at each output time (to save maps); its return
    value (a dict) is stored in the manifest under that label.
    """
    run_dir = Path(run_dir)
    run_dir.mkdir(parents=True, exist_ok=True)
    ckpt = run_dir / "checkpoint.npz"
    man_path = run_dir / "manifest.json"
    man = json.loads(man_path.read_text(encoding="utf-8")) if man_path.exists() else {}
    man.setdefault("created", dt.datetime.now(dt.UTC).isoformat(timespec="seconds"))
    man.update(manifest or {})
    man["software"] = software_versions()
    man.setdefault("outputs", {})
    man.setdefault("log", [])

    if ckpt.exists():
        # Read inside "with" so the file is closed again: Windows cannot replace a file that
        # is still open, and the next checkpoint overwrites this one.
        with np.load(ckpt) as data:
            state = {k: data[k] for k in data.files}
        solver.set_state(state)
        log(f"resumed from checkpoint at t = {solver.t:.0f} s ({solver.steps} steps)")
        man["resumed"] = man.get("resumed", 0) + 1

    wall0 = time.perf_counter()
    wall_used = man.get("wall_seconds", 0.0)
    last_ckpt = time.perf_counter()
    labels_at = {}
    for label, t in schedule.outputs.items():
        labels_at.setdefault(t, []).append(label)

    def save_manifest():
        man["wall_seconds"] = wall_used + (time.perf_counter() - wall0)
        man["steps"] = int(solver.steps)
        man["t"] = float(solver.t)
        tmp = man_path.with_suffix(".tmp")
        tmp.write_text(json.dumps(man, indent=1, default=str), encoding="utf-8")
        tmp.replace(man_path)

    for stop in schedule.stops():
        if stop <= solver.t:
            continue
        w0 = time.perf_counter()
        steps0 = solver.steps
        solver.run(stop)
        wall = time.perf_counter() - w0
        cells = solver.h.size
        rate = (solver.steps - steps0) * cells / wall / 1e6 if wall > 0 else float("nan")
        entry = {
            "t": stop,
            "steps": int(solver.steps),
            "volume_m3": solver.volume(),
            "boundary_volume_m3": float(solver.boundary_volume),
            "wet_cells": int(np.sum(solver.h > 0.01)),
            "mcells_per_s": round(rate, 2),
        }
        man["log"].append(entry)
        log(
            f"t = {stop / 86400:7.2f} d  steps {solver.steps:9d}  wet {entry['wet_cells']:7d}  "
            f"volume {entry['volume_m3'] / 1e6:9.2f} Mm3  {rate:6.1f} Mcell/s"
        )
        for label in labels_at.get(stop, []):
            if label not in man["outputs"]:
                man["outputs"][label] = (on_output(label, solver) if on_output else {}) or {}
        if time.perf_counter() - last_ckpt > schedule.checkpoint_every or stop == schedule.t_end:
            state = get_state(solver)
            tmp = run_dir / "checkpoint.tmp.npz"
            np.savez(tmp, **state)
            tmp.replace(ckpt)
            last_ckpt = time.perf_counter()
            save_manifest()
    man["finished"] = dt.datetime.now(dt.UTC).isoformat(timespec="seconds")
    save_manifest()
    return man
