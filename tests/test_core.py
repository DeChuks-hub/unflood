"""The C++ core must reproduce the Python reference, and give the same answer on any thread count.

Both implementations perform the same floating-point operations in the same order (the C++
even copies numpy's pairwise summation for inflow weights), so the comparison is bitwise.
"""

import numpy as np
import pytest

from ambaliya import analytic, core
from ambaliya.boundaries import Boundaries2D, Discharge, NormalDepth, Segment, Stage, TimeSeries
from ambaliya.solver2d import Solver2D

pytestmark = pytest.mark.skipif(not core.available(), reason="C++ core not built")


def assert_same_state(a, b):
    assert a.steps == b.steps and a.t == b.t
    np.testing.assert_array_equal(a.h, b.h)
    np.testing.assert_array_equal(a.hu, b.hu)
    np.testing.assert_array_equal(a.hv, b.hv)


def thacker_case(solver):
    th = analytic.ThackerPlanar()
    n = 60
    dx = th.length / n
    y, x = (np.mgrid[0:n, 0:n] + 0.5) * dx
    h0, u0, v0 = th.solution(x, y, 0.0)
    return solver(th.bed(x, y), h0, h0 * u0, h0 * v0, dx=dx), th.period / 2


def radial_case(solver):
    n = 61
    y, x = np.mgrid[0:n, 0:n] + 0.5
    r = np.hypot(x - n / 2, y - n / 2)
    return solver(np.zeros((n, n)), np.where(r < 12, 2.0, 0.5), dx=1.0), 3.0


def river_case(solver):
    """Inflow hydrograph, friction varying in space, stage and normal-depth boundaries."""
    ny, nx, dx = 20, 40, 5.0
    y, x = (np.mgrid[0:ny, 0:nx] + 0.5) * dx
    z = 1.0 - x / 200.0 + 0.2 * np.exp(-((y - 50) ** 2) / 200.0)
    n_map = 0.03 + 0.02 * (y > 60)
    b = Boundaries2D(
        north="open",
        segments=[
            Segment("west", 5, 15, Discharge(TimeSeries([0, 300, 600], [5.0, 30.0, 10.0]))),
            Segment("south", 0, 10, Stage(0.6)),
            Segment("east", 0, 20, NormalDepth(5e-3)),
        ],
    )
    return solver(z, np.zeros_like(z), dx=dx, n=n_map, boundaries=b), 900.0


@pytest.mark.parametrize("case", [thacker_case, radial_case])
def test_cpp_matches_python_bitwise(case):
    """Frictionless cases use only +, -, *, / and sqrt, which IEEE 754 rounds exactly, so
    C++ and numpy must agree to the last bit on any platform."""
    py, t_end = case(Solver2D)
    cpp, _ = case(core.CoreSolver2D)
    py.run(t_end)
    cpp.run(t_end)
    assert_same_state(py, cpp)
    np.testing.assert_array_equal(py.h_max, cpp.h_max)


def test_cpp_matches_python_with_friction_and_boundaries():
    """Friction and inflows add cube roots and powers. Maths libraries need not round these
    exactly, and numpy may use its own SIMD versions, so the last bit can differ between
    platforms. (On Windows, where both use the same C runtime, this case is bitwise too.)"""
    py, t_end = river_case(Solver2D)
    cpp, _ = river_case(core.CoreSolver2D)
    py.run(t_end)
    cpp.run(t_end)
    assert py.steps == cpp.steps
    for a, b in ((py.h, cpp.h), (py.hu, cpp.hu), (py.hv, cpp.hv), (py.h_max, cpp.h_max)):
        np.testing.assert_allclose(b, a, rtol=1e-11, atol=1e-12)
    assert cpp.boundary_volume == pytest.approx(py.boundary_volume, rel=1e-11)


@pytest.mark.parametrize("schedule", ["static", "dynamic"])
def test_results_do_not_depend_on_the_thread_count(schedule):
    states = []
    try:
        for threads in (1, 2, 4, 8):
            core.set_num_threads(threads)
            s, t_end = river_case(core.CoreSolver2D)
            s.set_schedule(schedule)
            s.run(t_end)
            states.append(s)
    finally:
        core.set_num_threads(core.max_threads_default())
    for s in states[1:]:
        assert_same_state(states[0], s)


@pytest.mark.parametrize("case", [thacker_case, river_case])
def test_skipping_dry_cells_changes_nothing(case):
    """Dry cells far from water have zero fluxes, so skipping them must be exact."""
    on, t_end = case(core.CoreSolver2D)
    off, _ = case(lambda *a, **k: core.CoreSolver2D(*a, skip_dry=False, **k))
    on.run(t_end)
    off.run(t_end)
    assert_same_state(on, off)
    np.testing.assert_array_equal(on.h_max, off.h_max)


def test_checkpoint_and_resume_reproduce_an_uninterrupted_run():
    whole, _ = river_case(core.CoreSolver2D)
    whole.run(250.0)  # same stop (the last step before 250 s is shortened to land on it)
    whole.run(600.0)
    first, _ = river_case(core.CoreSolver2D)
    first.run(250.0)
    saved = first.get_state()
    resumed, _ = river_case(core.CoreSolver2D)
    resumed.set_state(saved)
    resumed.run(600.0)
    assert_same_state(whole, resumed)


def test_python_functions_are_rejected_with_a_clear_message():
    b = Boundaries2D(segments=[Segment("west", 0, 3, Discharge(lambda t: 1.0))])
    with pytest.raises(TypeError, match="TimeSeries"):
        core.CoreSolver2D(np.zeros((3, 3)), np.ones((3, 3)), dx=1.0, boundaries=b)


def test_bad_segments_raise():
    b = Boundaries2D(segments=[Segment("north", 0, 9, Discharge(1.0))])
    with pytest.raises(ValueError):
        core.CoreSolver2D(np.zeros((3, 3)), np.ones((3, 3)), dx=1.0, boundaries=b)
