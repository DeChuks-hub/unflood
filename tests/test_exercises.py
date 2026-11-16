"""Checks for YOUR kernels in exercises/my_kernels.py (see docs/LEARN.md).

A test is skipped while the function it checks still raises NotImplementedError, so this file
passes quietly until you start, and then tells you exactly what is wrong.
"""

import numpy as np
import pytest

from ambaliya import kernels as reference
from ambaliya.constants import G

from .conftest import load_my_kernels

mine = load_my_kernels()
rng = np.random.default_rng(7)


def implemented(fn, *args):
    try:
        fn(*args)
    except NotImplementedError:
        return False
    return True


one = np.ones(1)
needs_reconstruction = pytest.mark.skipif(
    not implemented(mine.hydrostatic_reconstruction, one, one, one, one),
    reason="hydrostatic_reconstruction not written yet",
)
needs_hll = pytest.mark.skipif(
    not implemented(mine.hll_flux, one, one, one, one, one, one), reason="hll_flux not written yet"
)
needs_cfl = pytest.mark.skipif(
    not implemented(mine.cfl_time_step, one, one, 1.0, 0.5), reason="cfl_time_step not written yet"
)


def states(n=2000, dry_fraction=0.2):
    h_l = rng.uniform(0, 5, n)
    h_r = rng.uniform(0, 5, n)
    h_l[rng.random(n) < dry_fraction] = 0.0
    h_r[rng.random(n) < dry_fraction] = 0.0
    u_l, u_r = rng.uniform(-4, 4, n), rng.uniform(-4, 4, n)
    v_l, v_r = rng.uniform(-2, 2, n), rng.uniform(-2, 2, n)
    u_l[h_l == 0] = 0.0
    u_r[h_r == 0] = 0.0
    return h_l, u_l, v_l, h_r, u_r, v_r


# ------------------------------------------------------------------ reconstruction
@needs_reconstruction
def test_reconstruction_matches_the_reference():
    h_l, h_r = rng.uniform(0, 3, 1000), rng.uniform(0, 3, 1000)
    z_l, z_r = rng.uniform(-2, 2, 1000), rng.uniform(-2, 2, 1000)
    got = mine.hydrostatic_reconstruction(h_l, z_l, h_r, z_r)
    want = reference.hydrostatic_reconstruction(h_l, z_l, h_r, z_r)
    for name, g_, w_ in zip(("h_l*", "h_r*", "dP_l", "dP_r"), got, want, strict=True):
        np.testing.assert_allclose(g_, w_, rtol=1e-12, atol=1e-12, err_msg=name)


@needs_reconstruction
def test_reconstruction_keeps_a_lake_level():
    z_l, z_r = rng.uniform(-3, 3, 500), rng.uniform(-3, 3, 500)
    h_l, h_r = 4.0 - z_l, 4.0 - z_r
    h_ls, h_rs, _, _ = mine.hydrostatic_reconstruction(h_l, z_l, h_r, z_r)
    np.testing.assert_allclose(
        h_ls, h_rs, atol=1e-13, err_msg="a lake at rest must give equal depths on both sides"
    )


@needs_reconstruction
def test_reconstruction_never_creates_water_or_negative_depth():
    h_l, h_r = rng.uniform(0, 2, 500), rng.uniform(0, 2, 500)
    z_l, z_r = rng.uniform(-3, 3, 500), rng.uniform(-3, 3, 500)
    h_ls, h_rs, _, _ = mine.hydrostatic_reconstruction(h_l, z_l, h_r, z_r)
    assert np.all(h_ls >= 0) and np.all(h_rs >= 0), "depths must never be negative"
    assert np.all(h_ls <= h_l + 1e-14) and np.all(h_rs <= h_r + 1e-14), "never add water"


# ---------------------------------------------------------------------------- HLL
@needs_hll
def test_hll_matches_the_reference_including_dry_states():
    args = states()
    got = mine.hll_flux(*args)
    want = reference.hll_flux(*args)
    for name, g_, w_ in zip(("F_h", "F_hu", "F_hv", "S_L", "S_R"), got, want, strict=True):
        np.testing.assert_allclose(g_, w_, rtol=1e-12, atol=1e-12, err_msg=name)


@needs_hll
def test_hll_is_consistent():
    h, u, v = rng.uniform(0.1, 5, 300), rng.uniform(-3, 3, 300), rng.uniform(-1, 1, 300)
    f_h, f_hu, f_hv, _, _ = mine.hll_flux(h, u, v, h, u, v)
    np.testing.assert_allclose(f_h, h * u, rtol=1e-12, err_msg="F(U, U) must equal F(U)")
    np.testing.assert_allclose(f_hu, h * u * u + 0.5 * G * h * h, rtol=1e-12)
    np.testing.assert_allclose(f_hv, h * u * v, rtol=1e-12, atol=1e-14)


@needs_hll
def test_hll_dry_front_speed():
    h, z = np.array([2.0]), np.zeros(1)
    _, _, _, s_l, s_r = mine.hll_flux(h, z, z, z, z, z)
    c = np.sqrt(G * 2.0)
    np.testing.assert_allclose(
        [s_l[0], s_r[0]],
        [-c, 2 * c],
        rtol=1e-14,
        err_msg="water spilling onto a dry bed: S_L = -c, S_R = 2c",
    )


# ---------------------------------------------------------------------------- CFL
@needs_cfl
def test_cfl_matches_the_reference():
    for _ in range(20):
        s_l, s_r = rng.uniform(-9, 0, 50), rng.uniform(0, 9, 50)
        dx, cfl = rng.uniform(0.1, 100), rng.uniform(0.1, 0.9)
        assert mine.cfl_time_step(s_l, s_r, dx, cfl) == pytest.approx(
            reference.cfl_time_step(s_l, s_r, dx, cfl), rel=1e-14
        )


@needs_cfl
def test_cfl_handles_a_still_domain():
    zero = np.zeros(5)
    assert mine.cfl_time_step(zero, zero, 1.0, 0.9) == np.inf
