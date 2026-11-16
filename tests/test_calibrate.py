"""Reaches along the river network, used by the bed inversion."""

from types import SimpleNamespace

import numpy as np

from ambaliya import calibrate
from ambaliya.geo import Grid


def y_shaped_case(dx=500.0):
    """Two rivers joining: one from the north edge, one from the east, out through the south."""
    ny, nx = 40, 30
    north = [(r, 10) for r in range(20)]
    east = [(20, c) for c in range(29, 10, -1)]
    main = [(r, 10) for r in range(20, 40)]
    channel = np.zeros((ny, nx), bool)
    for r, c in north + east + main:
        channel[r, c] = True
    return SimpleNamespace(
        grid=Grid("EPSG:32632", 0.0, ny * dx, dx, nx, ny),
        dx=dx,
        channel=channel,
        paths={"niger": north + main, "benue": east + main},
    )


def test_reaches_split_each_branch_by_distance_from_the_outlet():
    case = y_shaped_case()
    r = calibrate.build_reaches(case, length_m=5000.0)
    assert set(r.branch) == {"niger", "benue", "main"}
    # The shared stretch below the confluence is "main", 20 cells x 500 m = 10 km: 2 reaches.
    main = [k for k, b in enumerate(r.branch) if b == "main"]
    assert len(main) == 2
    # Every channel cell gets the reach of its nearest path cell.
    assert np.all(r.label[case.channel] >= 0)
    assert r.label[39, 10] == r.label[38, 10]  # the outlet's reach covers its neighbour


def test_smoothing_along_a_branch_ignores_gaps():
    case = y_shaped_case()
    r = calibrate.build_reaches(case, length_m=5000.0)
    values = np.zeros(len(r.names))
    niger = [k for k, b in enumerate(r.branch) if b == "niger"]
    benue = [k for k, b in enumerate(r.branch) if b == "benue"]
    k = max(niger, key=lambda i: r.distance_km[i])  # the uppermost Niger reach
    values[k] = 3.0
    gap = min(benue, key=lambda i: r.distance_km[i])
    values[gap] = np.nan  # a reach without an observation
    out = calibrate.smooth_along(values, r)
    assert 0 < out[k] < 3.0  # the spike is spread over its neighbours on the same branch
    assert np.isfinite(out[gap]) and out[gap] == 0.0  # the gap is filled from its neighbours
    assert all(out[i] == 0.0 for i in benue)  # other branches are untouched
