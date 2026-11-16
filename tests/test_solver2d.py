"""Verification of the 2D solver: balance, conservation, symmetry, wet/dry fronts, boundaries.

Error bounds are regression limits set at about 1.5x the value measured on 15 Nov 2026.
"""

import math

import numpy as np
import pytest

from ambaliya import analytic
from ambaliya.boundaries import Boundaries2D, Discharge, NormalDepth, Segment, Stage
from ambaliya.solver1d import Solver1D
from ambaliya.solver2d import Solver2D


def grid(ny, nx, dx):
    y, x = (np.mgrid[0:ny, 0:nx] + 0.5) * dx
    return x, y


def bumpy_bed_2d(x, y):
    return 0.6 * np.exp(-((x - 3) ** 2 + (y - 3) ** 2) / 0.5) + 0.3 * np.sin(x) * np.cos(y) + 0.2


def test_lake_at_rest_with_islands_stays_at_rest():
    x, y = grid(60, 80, 0.1)
    z = bumpy_bed_2d(x, y)
    h = analytic.lake_at_rest(z, 0.5)
    assert np.sum(h == 0) > 50
    s = Solver2D(z, h, dx=0.1)
    for _ in range(500):
        s.step(dt_max=0.01)
    assert max(np.abs(s.u).max(), np.abs(s.v).max()) < 1e-12
    wet = s.h > 0
    assert np.max(np.abs(s.h[wet] + z[wet] - 0.5)) < 1e-12


def test_mass_is_conserved_in_a_closed_box():
    x, y = grid(40, 50, 0.1)
    z = bumpy_bed_2d(x, y)
    h = np.where(x < 2.0, np.maximum(0.0, 1.0 - z), 0.0)
    s = Solver2D(z, h, dx=0.1, n=0.02)
    v0 = s.volume()
    s.run(3.0)
    assert s.steps > 250
    assert abs(s.volume() - v0) / v0 < 1e-13
    assert s.clipped_volume == 0.0 and np.all(s.h >= 0)


def test_radial_dam_break_is_symmetric():
    n = 61
    x, y = grid(n, n, 1.0)
    r = np.hypot(x - n / 2, y - n / 2)
    s = Solver2D(np.zeros((n, n)), np.where(r < 12, 2.0, 0.5), dx=1.0)
    s.run(3.0)
    np.testing.assert_array_equal(s.h, s.h.T)  # bitwise: x and y share the same arithmetic
    assert np.max(np.abs(s.h - s.h[:, ::-1])) < 1e-14
    assert np.max(np.abs(s.h - s.h[::-1, :])) < 1e-14
    np.testing.assert_array_equal(s.hu, s.hv.T)


def test_one_row_of_the_2d_solver_reproduces_the_1d_solver_bitwise():
    nx = 200
    xc = -50 + (np.arange(nx) + 0.5) * 0.5
    z1 = 0.3 * np.exp(-((xc - 10) ** 2) / 20)
    h1 = np.maximum(0, np.where(xc < 0, 2.0, 0.4) - z1)
    s1 = Solver1D(z1, h1, dx=0.5)
    s2 = Solver2D(z1[None, :], h1[None, :], dx=0.5, dy=1e6, cfl=s1.cfl)
    for _ in range(100):
        dt = s1.step()
        s2.step(dt=dt)
    np.testing.assert_array_equal(s2.h[0], s1.h)
    np.testing.assert_array_equal(s2.hu[0], s1.q)


def thacker_error(n_cells):
    th = analytic.ThackerPlanar()
    dx = th.length / n_cells
    x, y = grid(n_cells, n_cells, dx)
    h0, u0, v0 = th.solution(x, y, 0.0)
    s = Solver2D(th.bed(x, y), h0, h0 * u0, h0 * v0, dx=dx)
    v_start = s.volume()
    s.run(th.period)
    h_exact, _, _ = th.solution(x, y, th.period)
    err = float(np.abs(s.h - h_exact).sum() * dx * dx / th.length**2)
    return err, s, v_start


def test_thacker_planar_oscillation_moving_wet_dry_fronts():
    err50, s, v0 = thacker_error(50)
    assert err50 < 6e-3  # measured 4.00e-3 after one full period
    assert abs(s.volume() - v0) / v0 < 1e-13
    assert np.all(s.h >= 0) and s.clipped_volume == 0.0


@pytest.mark.slow
def test_thacker_converges():
    err50, _, _ = thacker_error(50)
    err100, _, _ = thacker_error(100)
    assert math.log2(err50 / err100) > 0.7  # measured 0.84


def test_inflow_volume_balances_storage_and_outflow():
    x, _ = grid(20, 40, 5.0)
    z = 1.0 - x / 200.0
    b = Boundaries2D(east="open", segments=[Segment("west", 5, 15, Discharge(20.0), "river")])
    s = Solver2D(z, np.zeros_like(z), dx=5.0, n=0.03, boundaries=b)
    s.run(600.0)
    assert s.volume() > 1000
    assert abs(s.volume() - s.boundary_volume) < 1e-12 * s.volume() * 100


def test_channel_reaches_normal_depth_in_both_orientations():
    slope, n, q = 1e-3, 0.03, 2.0
    h_normal = (n * q / math.sqrt(slope)) ** 0.6
    ny, nx, dx = 3, 50, 40.0
    x = (np.arange(nx) + 0.5) * dx
    z = np.tile((nx * dx - x) * slope, (ny, 1))
    b = Boundaries2D(
        segments=[
            Segment("west", 0, ny, Discharge(q * ny * dx)),
            Segment("east", 0, ny, NormalDepth(slope)),
        ]
    )
    s = Solver2D(z, np.full_like(z, 0.8 * h_normal), dx=dx, n=n, boundaries=b)
    s.run(4000.0)
    assert np.max(np.abs(s.h - h_normal)) / h_normal < 0.017  # measured 1.11e-2 at dx = 40 m
    b_t = Boundaries2D(
        segments=[
            Segment("north", 0, ny, Discharge(q * ny * dx)),
            Segment("south", 0, ny, NormalDepth(slope)),
        ]
    )
    s_t = Solver2D(z.T.copy(), np.full_like(z.T, 0.8 * h_normal), dx=dx, n=n, boundaries=b_t)
    s_t.run(4000.0)
    np.testing.assert_array_equal(s_t.h, s.h.T)


def test_stage_boundary_at_the_lake_level_keeps_the_lake_still():
    x, y = grid(30, 30, 0.1)
    z = bumpy_bed_2d(x, y)
    h = analytic.lake_at_rest(z, 0.7)
    b = Boundaries2D(segments=[Segment("east", 0, 30, Stage(0.7))])
    s = Solver2D(z, h, dx=0.1, boundaries=b)
    for _ in range(300):
        s.step(dt_max=0.01)
    assert max(np.abs(s.u).max(), np.abs(s.v).max()) < 1e-12


def test_segments_must_fit_the_grid():
    with pytest.raises(ValueError):
        Solver2D(
            np.zeros((5, 5)),
            np.ones((5, 5)),
            dx=1.0,
            boundaries=Boundaries2D(segments=[Segment("west", 2, 9, Discharge(1.0))]),
        )
