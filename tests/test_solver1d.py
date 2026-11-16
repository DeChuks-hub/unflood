"""Verification of the 1D solver against exact solutions and conservation laws.

Error bounds are regression limits: about 1.5x the error measured when the test was written
(15 Nov 2026), so a real loss of accuracy fails while round-off differences between machines do
not. The measured values are in the comments.
"""

import math

import numpy as np
import pytest

from ambaliya import analytic
from ambaliya.boundaries import Discharge, NormalDepth, Stage
from ambaliya.solver1d import Solver1D


def centres(n, length, x0=0.0):
    dx = length / n
    return x0 + (np.arange(n) + 0.5) * dx, dx


def l1(a, b, dx, length):
    return float(np.sum(np.abs(a - b)) * dx / length)


def bumpy_bed(x):
    return 0.6 * np.exp(-((x - 3.0) ** 2) / 0.3) + 0.25 * np.sin(2.0 * x) + 0.3


# ------------------------------------------------------------------------- well-balancing
def test_lake_at_rest_stays_at_rest_over_a_bumpy_bed_with_islands():
    x, dx = centres(200, 10.0)
    z = bumpy_bed(x)
    eta = 0.6
    h = analytic.lake_at_rest(z, eta)
    assert np.any(h == 0), "the test needs dry cells (islands)"
    s = Solver1D(z, h, dx=dx)
    for _ in range(2000):
        s.step(dt_max=0.01)
    assert np.max(np.abs(s.u)) < 1e-12
    wet = s.h > 0
    assert np.max(np.abs(s.h[wet] + z[wet] - eta)) < 1e-12
    np.testing.assert_array_equal(s.h == 0, h == 0)  # no cell wetted or dried


# --------------------------------------------------------------------- mass conservation
def test_mass_is_conserved_in_a_closed_box():
    x, dx = centres(300, 10.0)
    z = bumpy_bed(x)
    h = np.where(x < 4.0, np.maximum(0.0, 1.4 - z), 0.0)  # dam break onto dry bumps
    s = Solver1D(z, h, dx=dx, n=0.02)
    v0 = s.volume()
    s.run(20.0)  # long enough to slosh off both walls
    assert s.steps > 1000
    assert abs(s.volume() - v0) / v0 < 1e-13
    assert s.clipped_volume == 0.0
    assert np.all(s.h >= 0)


def test_a_single_wet_cell_on_a_dry_bed_spreads_without_going_negative():
    """The case that motivates face-based wave speeds in the time step."""
    x, dx = centres(101, 10.0)
    h = np.zeros_like(x)
    h[50] = 1.0
    s = Solver1D(np.zeros_like(x), h, dx=dx)
    v0 = s.volume()
    for _ in range(200):
        s.step()
        assert np.all(s.h >= 0)
    assert s.clipped_volume == 0.0
    assert s.volume() == pytest.approx(v0, rel=1e-14)


# ------------------------------------------------------------------------------ dam breaks
@pytest.mark.parametrize(
    ("case", "h_r", "bound_400"),
    [("stoker", 0.5, 8.5e-3), ("ritter", 0.0, 1.2e-2)],  # measured 5.69e-3 and 7.77e-3
)
def test_dam_break_matches_the_exact_solution(case, h_r, bound_400):
    errors = {}
    for n in (200, 400, 800):
        x, dx = centres(n, 100.0, x0=-50.0)
        s = Solver1D(np.zeros(n), np.where(x < 0, 2.0, h_r), dx=dx)
        s.run(5.0)
        if case == "stoker":
            h_exact, _ = analytic.stoker(x, 5.0, 2.0, h_r)
        else:
            h_exact, _ = analytic.ritter(x, 5.0, 2.0)
        errors[n] = l1(s.h, h_exact, dx, 100.0)
        assert np.all(s.h >= 0)
    assert errors[400] < bound_400
    order = math.log2(errors[400] / errors[800])
    assert order > 0.6, f"observed order {order:.2f} (expected ~0.8 with a shock or dry front)"
    assert errors[200] > errors[400] > errors[800]


def test_ritter_front_lags_but_converges():
    """First-order schemes smear the thin tip of a front running onto a dry bed.

    The exact depth falls to zero quadratically at x = 2 sqrt(g h_L) t, and numerical
    diffusion rounds that tip off, so the 1 cm contour trails the exact one. Measured lags:
    2.12 m (N = 800) and 1.19 m (N = 1600), an order of about 0.8; the 1 mm contour converges
    more slowly (order about 0.5). This is reported as a limitation, not hidden.
    """
    lags = {}
    for n in (800, 1600):
        x, dx = centres(n, 100.0, x0=-50.0)
        s = Solver1D(np.zeros(n), np.where(x < 0, 2.0, 0.0), dx=dx)
        s.run(5.0)
        h_exact, _ = analytic.ritter(x, 5.0, 2.0)
        lags[n] = x[h_exact > 1e-2].max() - x[s.h > 1e-2].max()
    assert 0 <= lags[1600] < lags[800] < 3.2


# ------------------------------------------------------------------ steady flows and BCs
def test_subcritical_flow_over_a_bump_converges_at_first_order():
    errors = {}
    for n in (50, 100):
        x, dx = centres(n, 25.0)
        z = analytic.bump_bed(x)
        s = Solver1D(z, np.maximum(2.0 - z, 0), dx=dx, left=Discharge(4.42), right=Stage(2.0))
        s.run(300.0)
        errors[n] = l1(s.h, analytic.subcritical_bump(x), dx, 25.0)
    assert errors[100] < 4.3e-3  # measured 2.89e-3
    assert math.log2(errors[50] / errors[100]) > 0.85  # smooth solution: order ~1


def test_uniform_flow_reaches_mannings_normal_depth():
    """Friction verification: q = h^(5/3) S^(1/2) / n on a constant slope."""
    slope, n, q = 1e-3, 0.03, 2.0
    h_normal = (n * q / math.sqrt(slope)) ** 0.6
    x, dx = centres(100, 2000.0)
    s = Solver1D(
        (2000.0 - x) * slope,
        np.full(100, 0.5 * h_normal),
        dx=dx,
        n=n,
        left=Discharge(q),
        right=NormalDepth(slope),
    )
    s.run(12000.0)
    assert np.max(np.abs(s.h - h_normal)) / h_normal < 0.015  # measured 1.0e-2 at dx = 20 m


def test_inflow_and_outflow_volumes_balance_exactly():
    x, dx = centres(100, 2000.0)
    slope = 1e-3

    def q_in(t):
        return 1.0 + 0.5 * math.sin(t / 500.0)

    s = Solver1D(
        (2000.0 - x) * slope,
        np.full(100, 0.3),
        dx=dx,
        n=0.035,
        left=Discharge(q_in),
        right=NormalDepth(slope),
    )
    v0 = s.volume()
    s.run(5000.0)
    assert abs(s.volume() - v0 - s.boundary_volume) < 1e-12 * v0 * 100


def test_run_lands_exactly_on_the_end_time():
    x, dx = centres(50, 10.0)
    s = Solver1D(np.zeros(50), np.where(x < 5, 1.0, 0.5), dx=dx)
    s.run(0.7317)
    assert s.t == 0.7317
