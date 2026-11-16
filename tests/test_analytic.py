"""Check the exact solutions themselves before using them to judge the solvers."""

import math

import numpy as np

from ambaliya import analytic
from ambaliya.constants import G


def test_stoker_middle_state_satisfies_both_jump_conditions():
    h_l, h_r = 2.0, 0.5
    h_m, u_m, s = analytic.stoker_middle_state(h_l, h_r)
    assert h_r < h_m < h_l
    # Rarefaction (Riemann invariant) on the left.
    assert math.isclose(u_m + 2 * math.sqrt(G * h_m), 2 * math.sqrt(G * h_l), rel_tol=1e-12)
    # Rankine-Hugoniot for mass and momentum across the shock (still water ahead).
    assert math.isclose(s * (h_m - h_r), h_m * u_m, rel_tol=1e-12)
    mom_jump = (h_m * u_m**2 + 0.5 * G * h_m**2) - 0.5 * G * h_r**2
    assert math.isclose(s * h_m * u_m, mom_jump, rel_tol=1e-10)


def test_dam_break_solutions_conserve_mass():
    x = np.linspace(-60, 60, 240001)
    dx = x[1] - x[0]
    for h, _ in (analytic.stoker(x, 5.0, 2.0, 0.5), analytic.ritter(x, 5.0, 2.0)):
        h0 = np.where(x < 0, 2.0, h[-1])
        assert abs(np.trapezoid(h, dx=dx) - np.trapezoid(h0, dx=dx)) < 1e-3


def test_ritter_is_the_dry_limit_of_stoker():
    x = np.linspace(-30, 40, 701)
    h_s, _ = analytic.stoker(x, 3.0, 1.0, 1e-9)
    h_r, _ = analytic.ritter(x, 3.0, 1.0)
    assert np.max(np.abs(h_s - h_r)) < 2e-3


def test_thacker_solution_satisfies_the_shallow_water_equations():
    """Finite-difference residuals of the exact solution vanish in the wet interior."""
    th = analytic.ThackerPlanar()
    x, y, t = 2.2, 1.9, 0.7  # a wet point
    d = 1e-5

    def h(xx, yy, tt):
        return th.solution(np.array(xx), np.array(yy), tt)[0]

    hh, uu, vv = (float(a) for a in th.solution(np.array(x), np.array(y), t))
    assert hh > 0.01
    h_t = (h(x, y, t + d) - h(x, y, t - d)) / (2 * d)
    h_x = (h(x + d, y, t) - h(x - d, y, t)) / (2 * d)
    h_y = (h(x, y + d, t) - h(x, y - d, t)) / (2 * d)
    mass = h_t + uu * h_x + vv * h_y  # u and v are uniform in space
    assert abs(mass) < 1e-8
    eta_x = h_x + (float(th.bed(x + d, y)) - float(th.bed(x - d, y))) / (2 * d)
    u_t = (
        th.solution(np.array(x), np.array(y), t + d)[1]
        - th.solution(np.array(x), np.array(y), t - d)[1]
    ) / (2 * d)
    assert abs(float(u_t) + G * float(eta_x)) < 1e-6  # u_t + g d(eta)/dx = 0


def test_subcritical_bump_has_constant_energy_and_stays_subcritical():
    x = np.linspace(0, 25, 251)
    q, h_out = 4.42, 2.0
    h = analytic.subcritical_bump(x, q, h_out)
    energy = q * q / (2 * G * h * h) + h + analytic.bump_bed(x)
    np.testing.assert_allclose(energy, energy[-1], rtol=1e-12)
    assert np.all(h > (q * q / G) ** (1 / 3))
    assert h[-1] == np.float64(h[-1]) and abs(h[-1] - h_out) < 1e-12
