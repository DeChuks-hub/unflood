"""Unit tests for the three key kernels and the friction update.

These are the specification for the teaching exercises: a correct hll_flux,
hydrostatic_reconstruction and cfl_time_step must pass every test here.
"""

import numpy as np
import pytest

from ambaliya.constants import G
from ambaliya.friction import manning_friction
from ambaliya.kernels import cfl_time_step, hll_flux, hydrostatic_reconstruction, velocity

rng = np.random.default_rng(20221013)


def random_wet_states(n=1000):
    h_l = rng.uniform(0.01, 10.0, n)
    h_r = rng.uniform(0.01, 10.0, n)
    u_l = rng.uniform(-5.0, 5.0, n)
    u_r = rng.uniform(-5.0, 5.0, n)
    v_l = rng.uniform(-2.0, 2.0, n)
    v_r = rng.uniform(-2.0, 2.0, n)
    return h_l, u_l, v_l, h_r, u_r, v_r


def physical_flux(h, u, v):
    return h * u, h * u * u + 0.5 * G * h * h, h * u * v


# ----------------------------------------------------------------------------- HLL flux
def test_hll_is_consistent_equal_states_give_the_physical_flux():
    h, u, v, _, _, _ = random_wet_states()
    f_h, f_hu, f_hv, _, _ = hll_flux(h, u, v, h, u, v)
    exact = physical_flux(h, u, v)
    np.testing.assert_allclose(f_h, exact[0], rtol=1e-13, atol=1e-13)
    np.testing.assert_allclose(f_hu, exact[1], rtol=1e-13, atol=1e-13)
    np.testing.assert_allclose(f_hv, exact[2], rtol=1e-13, atol=1e-13)


def test_hll_mirror_symmetry():
    """Swapping left and right and reversing the flow reverses the mass flux exactly."""
    h_l, u_l, v_l, h_r, u_r, v_r = random_wet_states()
    a = hll_flux(h_l, u_l, v_l, h_r, u_r, v_r)
    b = hll_flux(h_r, -u_r, v_r, h_l, -u_l, v_l)
    np.testing.assert_allclose(b[0], -a[0], rtol=0, atol=1e-13)  # mass flux changes sign
    np.testing.assert_allclose(b[1], a[1], rtol=1e-13, atol=1e-13)  # momentum flux does not
    # S_L' = -S_R exactly in real arithmetic; the additions round in a different order.
    np.testing.assert_allclose(b[3], -a[4], rtol=0, atol=1e-13)
    np.testing.assert_allclose(b[4], -a[3], rtol=0, atol=1e-13)


def test_hll_upwinds_supercritical_flow():
    """When both waves move right, the face sees only the left state."""
    h_l, h_r = np.array([1.0]), np.array([0.8])
    u_l, u_r = np.array([10.0]), np.array([9.0])  # Froude number about 3
    zero = np.zeros(1)
    f_h, f_hu, _, s_l, _ = hll_flux(h_l, u_l, zero, h_r, u_r, zero)
    assert s_l[0] > 0
    exact = physical_flux(h_l, u_l, zero)
    np.testing.assert_allclose([f_h[0], f_hu[0]], [exact[0][0], exact[1][0]], rtol=1e-14)


def test_hll_wave_speeds_bound_the_physical_ones():
    h_l, u_l, v_l, h_r, u_r, v_r = random_wet_states()
    _, _, _, s_l, s_r = hll_flux(h_l, u_l, v_l, h_r, u_r, v_r)
    assert np.all(s_l <= u_l - np.sqrt(G * h_l) + 1e-12)
    assert np.all(s_r >= u_r + np.sqrt(G * h_r) - 1e-12)


def test_hll_dry_bed_front_speed_is_u_plus_2c():
    h_l, u_l = np.array([2.0]), np.array([0.5])
    zero = np.zeros(1)
    _, _, _, s_l, s_r = hll_flux(h_l, u_l, zero, zero, zero, zero)
    c = np.sqrt(G * 2.0)
    np.testing.assert_allclose(s_l, u_l - c, rtol=1e-15)
    np.testing.assert_allclose(s_r, u_l + 2 * c, rtol=1e-15)
    # Water at rest spilling onto a dry bed: F_h = S_R h / 3 = (2/3) c h for u = 0.
    f_h0, *_ = hll_flux(h_l, zero, zero, zero, zero, zero)
    np.testing.assert_allclose(f_h0, 2.0 / 3.0 * c * 2.0, rtol=1e-14)
    # Mirror image: dry on the left.
    _, _, _, s_l2, s_r2 = hll_flux(zero, zero, zero, h_l, -u_l, zero)
    np.testing.assert_allclose(s_l2, -u_l - 2 * c, rtol=1e-15)
    np.testing.assert_allclose(s_r2, -u_l + c, rtol=1e-15)


def test_hll_both_dry_gives_no_flux_and_no_speed():
    zero = np.zeros(3)
    out = hll_flux(zero, zero, zero, zero, zero, zero)
    for a in out:
        np.testing.assert_array_equal(a, 0.0)


def test_hll_keeps_the_intermediate_depth_non_negative():
    """The HLL average state h_HLL = (S_R h_R - S_L h_L - (q_R - q_L)) / (S_R - S_L) >= 0."""
    h_l, u_l, v_l, h_r, u_r, v_r = random_wet_states()
    u_l = 3 * u_l  # include strong rarefactions
    _, _, _, s_l, s_r = hll_flux(h_l, u_l, v_l, h_r, u_r, v_r)
    h_star = (s_r * h_r - s_l * h_l - (h_r * u_r - h_l * u_l)) / (s_r - s_l)
    assert np.all(h_star >= -1e-12)


# ------------------------------------------------------------- hydrostatic reconstruction
def test_reconstruction_of_a_lake_at_rest_gives_equal_states():
    z_l = rng.uniform(-3, 3, 500)
    z_r = rng.uniform(-3, 3, 500)
    eta = 4.0
    h_l, h_r = eta - z_l, eta - z_r
    h_ls, h_rs, dp_l, dp_r = hydrostatic_reconstruction(h_l, z_l, h_r, z_r)
    np.testing.assert_allclose(h_ls, h_rs, rtol=0, atol=1e-14)
    np.testing.assert_allclose(h_ls, eta - np.maximum(z_l, z_r), rtol=0, atol=1e-14)
    # The corrections restore each side's own hydrostatic pressure: F* + dP = g h^2 / 2.
    np.testing.assert_allclose(0.5 * G * h_ls**2 + dp_l, 0.5 * G * h_l**2, rtol=1e-13)
    np.testing.assert_allclose(0.5 * G * h_rs**2 + dp_r, 0.5 * G * h_r**2, rtol=1e-13)


def test_reconstruction_never_adds_water_and_never_goes_negative():
    h_l = rng.uniform(0, 2, 500)
    h_r = rng.uniform(0, 2, 500)
    z_l = rng.uniform(-3, 3, 500)
    z_r = rng.uniform(-3, 3, 500)
    h_ls, h_rs, dp_l, dp_r = hydrostatic_reconstruction(h_l, z_l, h_r, z_r)
    assert np.all((0 <= h_ls) & (h_ls <= h_l + 1e-14))
    assert np.all((0 <= h_rs) & (h_rs <= h_r + 1e-14))
    assert np.all(dp_l >= -1e-12) and np.all(dp_r >= -1e-12)


def test_reconstruction_blocks_water_below_a_higher_neighbour():
    """A pond whose surface is below the next cell's bed sees a dry face (no flux)."""
    h_ls, h_rs, dp_l, dp_r = hydrostatic_reconstruction(
        np.array([0.5]), np.array([0.0]), np.array([0.0]), np.array([1.0])
    )
    assert h_ls[0] == 0 and h_rs[0] == 0
    np.testing.assert_allclose(dp_l, 0.5 * G * 0.25)  # the full pressure acts on the pond
    assert dp_r[0] == 0


def test_reconstruction_on_a_flat_bed_changes_nothing():
    h_l = rng.uniform(0, 2, 100)
    h_r = rng.uniform(0, 2, 100)
    z = np.full(100, 1.7)
    h_ls, h_rs, dp_l, dp_r = hydrostatic_reconstruction(h_l, z, h_r, z)
    np.testing.assert_allclose(h_ls, h_l, atol=1e-15)
    np.testing.assert_allclose(h_rs, h_r, atol=1e-15)
    np.testing.assert_allclose(dp_l, 0, atol=1e-14)
    np.testing.assert_allclose(dp_r, 0, atol=1e-14)


# ------------------------------------------------------------------------- CFL time step
def test_cfl_time_step_uses_the_fastest_wave_in_either_direction():
    s_l = np.array([-1.0, -7.0, 0.0])
    s_r = np.array([2.0, 3.0, 5.0])
    assert cfl_time_step(s_l, s_r, dx=10.0, cfl=0.5) == pytest.approx(0.5 * 10.0 / 7.0)


def test_cfl_time_step_is_infinite_when_nothing_moves():
    zero = np.zeros(4)
    assert cfl_time_step(zero, zero, dx=1.0, cfl=0.9) == np.inf


def test_cfl_time_step_scales_with_dx_and_cfl():
    s = np.array([4.0])
    base = cfl_time_step(-s, s, dx=1.0, cfl=0.5)
    assert cfl_time_step(-s, s, dx=2.0, cfl=0.5) == pytest.approx(2 * base)
    assert cfl_time_step(-s, s, dx=1.0, cfl=0.25) == pytest.approx(base / 2)


# ------------------------------------------------------------------------------ friction
def test_friction_only_slows_the_flow_and_never_reverses_it():
    h = rng.uniform(1e-4, 5, 1000)
    hu = rng.uniform(-3, 3, 1000)
    hv = rng.uniform(-3, 3, 1000)
    for dt in (1e-3, 1.0, 1e6):  # even absurd time steps stay stable
        hu2, hv2 = manning_friction(h, hu, hv, 0.035, dt)
        assert np.all(np.sign(hu2) * np.sign(hu) >= 0)
        assert np.all(np.abs(hu2) <= np.abs(hu)) and np.all(np.abs(hv2) <= np.abs(hv))
        np.testing.assert_allclose(hu2 * hv, hv2 * hu, rtol=1e-12, atol=1e-15)  # direction kept


def test_friction_matches_the_explicit_rate_for_small_steps():
    h, hu = np.array([2.0]), np.array([3.0])
    n, dt = 0.03, 1e-6
    hu2, _ = manning_friction(h, hu, None, n, dt)
    u = hu / h
    rate = -G * n**2 * u * abs(u) / h ** (1 / 3)
    np.testing.assert_allclose((hu2 - hu) / dt, rate, rtol=1e-5)


def test_friction_zeroes_dry_cells_and_ignores_zero_roughness():
    h = np.array([0.0, 1e-9, 1.0])
    hu = np.array([0.0, 1e-9, 2.0])
    hu2, _ = manning_friction(h, hu, None, 0.0, 10.0)
    np.testing.assert_array_equal(hu2, [0.0, 0.0, 2.0])


def test_velocity_is_zero_in_dry_cells():
    np.testing.assert_array_equal(
        velocity(np.array([0.0, 1e-9, 2.0]), np.array([1.0, 1.0, 1.0])), [0.0, 0.0, 0.5]
    )
