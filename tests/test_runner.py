"""A run interrupted and resumed from its checkpoint must equal an uninterrupted run, bitwise."""

import json

import numpy as np

from ambaliya.boundaries import Boundaries2D, Discharge, NormalDepth, Segment, TimeSeries
from ambaliya.runner import Schedule, run
from ambaliya.solver2d import Solver2D


def make_solver():
    ny, nx, dx = 12, 20, 10.0
    x = (np.arange(nx) + 0.5) * dx
    z = np.tile(1.0 - x / 400.0, (ny, 1))
    b = Boundaries2D(
        segments=[
            Segment("west", 3, 9, Discharge(TimeSeries([0, 100], [2, 6]))),
            Segment("east", 0, ny, NormalDepth(2.5e-3)),
        ]
    )
    return Solver2D(z, np.zeros_like(z), dx=dx, n=0.03, boundaries=b)


def test_resumed_run_equals_uninterrupted_run(tmp_path):
    outputs = {"mid": 150.0}
    whole = make_solver()
    run(
        whole,
        Schedule(t_end=400.0, outputs=outputs, report_every=100.0, checkpoint_every=0.0),
        tmp_path / "whole",
        log=lambda *_: None,
    )

    part = make_solver()  # "crashes" after 200 s ...
    run(
        part,
        Schedule(t_end=200.0, outputs=outputs, report_every=100.0, checkpoint_every=0.0),
        tmp_path / "resumed",
        log=lambda *_: None,
    )
    again = make_solver()  # ... and a fresh process resumes from the checkpoint
    man = run(
        again,
        Schedule(t_end=400.0, outputs=outputs, report_every=100.0, checkpoint_every=0.0),
        tmp_path / "resumed",
        log=lambda *_: None,
    )
    assert man["resumed"] == 1
    assert again.steps == whole.steps and again.t == whole.t
    np.testing.assert_array_equal(again.h, whole.h)
    np.testing.assert_array_equal(again.hu, whole.hu)
    np.testing.assert_array_equal(again.h_max, whole.h_max)


def test_manifest_records_outputs_and_log(tmp_path):
    s = make_solver()
    calls = []
    man = run(
        s,
        Schedule(t_end=200.0, outputs={"a": 50.0, "b": 200.0}, report_every=100.0),
        tmp_path / "r",
        manifest={"case": "test"},
        on_output=lambda label, solver: calls.append(label) or {"t": solver.t},
        log=lambda *_: None,
    )
    assert calls == ["a", "b"]
    saved = json.loads((tmp_path / "r" / "manifest.json").read_text(encoding="utf-8"))
    assert saved["case"] == "test" and saved["outputs"]["a"]["t"] == 50.0
    assert [e["t"] for e in saved["log"]] == [50.0, 100.0, 200.0]
    assert man["finished"]
