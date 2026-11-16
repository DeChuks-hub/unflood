"""Exact solutions of the shallow-water equations, used to verify the solvers.

Each function returns point values at the given coordinates. Sources (verify before citing):

* Ritter (1892): dam break onto a dry bed.
* Stoker (1957): dam break onto a wet bed.
* Thacker (1981): planar water surface oscillating in a parabolic bowl, with moving wet/dry
  fronts; the parameters follow the SWASHES collection (Delestre et al. 2013).
* Steady subcritical flow over a bump: Bernoulli's equation with constant discharge, as in
  SWASHES (Delestre et al. 2013), originally Goutal and Maurel (1997).
"""

from __future__ import annotations

import math

import numpy as np

from ambaliya.constants import G


def _bisect(f, lo: float, hi: float, iters: int = 200) -> float:
    """Root of f in [lo, hi] by bisection (f(lo) and f(hi) must differ in sign)."""
    f_lo = f(lo)
    if f_lo * f(hi) > 0:
        raise ValueError("root not bracketed")
    for _ in range(iters):
        mid = 0.5 * (lo + hi)
        f_mid = f(mid)
        if f_mid == 0.0 or hi - lo < 1e-15 * max(1.0, abs(mid)):
            return mid
        if (f_mid > 0) == (f_lo > 0):
            lo, f_lo = mid, f_mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def lake_at_rest(z: np.ndarray, eta: float) -> np.ndarray:
    """Depth of a lake at rest with surface level ``eta`` over bed ``z`` (dry above it)."""
    return np.maximum(0.0, eta - np.asarray(z, dtype=float))


def ritter(x, t: float, h_l: float, x0: float = 0.0, g: float = G):
    """Dam break onto a dry bed (Ritter 1892). Returns ``(h, u)`` at positions ``x``.

    A rarefaction fan spans -c_L t <= x - x0 <= 2 c_L t, where c_L = sqrt(g h_L). Inside it
    u = 2/3 (xi + c_L) and h = (2 c_L - xi)^2 / (9 g), with xi = (x - x0)/t.
    """
    x = np.asarray(x, dtype=float)
    c_l = math.sqrt(g * h_l)
    if t <= 0:
        return np.where(x < x0, h_l, 0.0), np.zeros_like(x)
    xi = (x - x0) / t
    h = np.where(xi < -c_l, h_l, np.where(xi <= 2 * c_l, (2 * c_l - xi) ** 2 / (9 * g), 0.0))
    u = np.where((xi >= -c_l) & (xi <= 2 * c_l), 2.0 / 3.0 * (xi + c_l), 0.0)
    return h, u


def stoker_middle_state(h_l: float, h_r: float, g: float = G):
    """Middle depth h_m, velocity u_m and shock speed S of the wet-bed dam break.

    Two conditions meet in the middle state: the left rarefaction gives u_m = 2 (c_L - c_m),
    and the right-moving shock (Rankine-Hugoniot, still water ahead) gives
    u_m = (h_m - h_R) sqrt(g (h_m + h_R) / (2 h_m h_R)). Mass conservation across the shock
    gives its speed S = h_m u_m / (h_m - h_R).
    """
    if not h_l > h_r > 0:
        raise ValueError("Stoker's solution needs h_l > h_r > 0")
    c_l = math.sqrt(g * h_l)

    def mismatch(h_m: float) -> float:
        u_rare = 2.0 * (c_l - math.sqrt(g * h_m))
        u_shock = (h_m - h_r) * math.sqrt(g * (h_m + h_r) / (2.0 * h_m * h_r))
        return u_rare - u_shock

    h_m = _bisect(mismatch, h_r, h_l)
    u_m = 2.0 * (c_l - math.sqrt(g * h_m))
    s = h_m * u_m / (h_m - h_r)
    return h_m, u_m, s


def stoker(x, t: float, h_l: float, h_r: float, x0: float = 0.0, g: float = G):
    """Dam break onto a wet bed (Stoker 1957). Returns ``(h, u)`` at positions ``x``."""
    x = np.asarray(x, dtype=float)
    if t <= 0:
        return np.where(x < x0, h_l, h_r), np.zeros_like(x)
    h_m, u_m, s = stoker_middle_state(h_l, h_r, g)
    c_l = math.sqrt(g * h_l)
    c_m = math.sqrt(g * h_m)
    xi = (x - x0) / t
    fan = (xi >= -c_l) & (xi < u_m - c_m)
    middle = (xi >= u_m - c_m) & (xi < s)
    h = np.where(xi < -c_l, h_l, h_r)
    u = np.zeros_like(x)
    h = np.where(fan, (2 * c_l - xi) ** 2 / (9 * g), h)
    u = np.where(fan, 2.0 / 3.0 * (xi + c_l), u)
    h = np.where(middle, h_m, h)
    u = np.where(middle, u_m, u)
    return h, u


class ThackerPlanar:
    """Thacker's planar surface oscillating in a paraboloid (2D, frictionless).

    Bed:      z(x, y) = -h0 (1 - r^2 / a^2),   r^2 = (x - L/2)^2 + (y - L/2)^2
    Surface:  eta(x, y, t) = (e h0 / a^2) (2 (x - L/2) cos(w t) + 2 (y - L/2) sin(w t) - e)
    Depth:    h = max(0, eta - z)
    Velocity: u = -e w sin(w t),  v = e w cos(w t)  (uniform in the wet region)
    with w = sqrt(2 g h0) / a. The shoreline is a circle of radius a whose centre circles the
    bowl's centre at radius e, once every period T = 2 pi / w.
    """

    def __init__(self, a: float = 1.0, h0: float = 0.1, e: float = 0.5, length: float = 4.0, g=G):
        self.a, self.h0, self.e, self.length, self.g = a, h0, e, length, g
        self.omega = math.sqrt(2.0 * g * h0) / a
        self.period = 2.0 * math.pi / self.omega

    def bed(self, x, y):
        xc = np.asarray(x) - self.length / 2
        yc = np.asarray(y) - self.length / 2
        return -self.h0 * (1.0 - (xc**2 + yc**2) / self.a**2)

    def solution(self, x, y, t: float):
        """Return ``(h, u, v)`` at points (x, y) and time t."""
        xc = np.asarray(x) - self.length / 2
        yc = np.asarray(y) - self.length / 2
        wt = self.omega * t
        eta = (self.e * self.h0 / self.a**2) * (
            2.0 * xc * math.cos(wt) + 2.0 * yc * math.sin(wt) - self.e
        )
        h = np.maximum(0.0, eta - self.bed(x, y))
        wet = h > 0
        u = np.where(wet, -self.e * self.omega * math.sin(wt), 0.0)
        v = np.where(wet, self.e * self.omega * math.cos(wt), 0.0)
        return h, u, v


def bump_bed(x):
    """Bed of the SWASHES bump tests: a parabolic bump of height 0.2 m between x = 8 and 12 m."""
    x = np.asarray(x, dtype=float)
    return np.where((x > 8.0) & (x < 12.0), 0.2 - 0.05 * (x - 10.0) ** 2, 0.0)


def subcritical_bump(x, q: float = 4.42, h_out: float = 2.0, g: float = G):
    """Steady subcritical flow over the SWASHES bump. Returns the depth ``h`` at ``x``.

    With a constant discharge q per unit width and no friction, the energy head is the same
    everywhere: q^2 / (2 g h^2) + h + z = q^2 / (2 g h_out^2) + h_out (bed is 0 at the outlet).
    At each point we take the subcritical root, h above the critical depth (q^2 / g)^(1/3).
    """
    head = q * q / (2 * g * h_out * h_out) + h_out
    h_crit = (q * q / g) ** (1.0 / 3.0)
    z = bump_bed(x)
    out = np.empty_like(z)
    for i, zi in enumerate(np.ravel(z)):

        def energy_gap(h, zi=zi):
            return q * q / (2 * g * h * h) + h + zi - head

        out.flat[i] = _bisect(energy_gap, h_crit, head - zi + 1.0)
    return out
