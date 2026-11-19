"""The no-data demo: it must run anywhere, conserve water and send the flood downhill."""

import numpy as np

from ambaliya import cli, demo


def front(h: np.ndarray) -> int:
    """Easternmost wet column."""
    return int(np.flatnonzero((h > 0.01).any(axis=0)).max())


def test_demo_conserves_water_and_floods_downhill():
    r = demo.run(times=(10.0, 30.0), nx=60, ny=30, dx=20.0, use_core=False)
    assert r["relative_volume_change"] < 1e-12  # closed walls
    reservoir_edge = int(0.15 * 60)
    assert front(r["depths"][30.0]) > front(r["depths"][10.0]) > reservoir_edge
    assert all(np.all(h >= 0) for h in r["depths"].values())


def test_demo_command_writes_a_figure(tmp_path, capsys):
    out = tmp_path / "demo.png"
    assert cli.main(["demo", "--quick", "--out", str(out)]) == 0
    assert out.stat().st_size > 10_000
    assert "relative volume change" in capsys.readouterr().out
