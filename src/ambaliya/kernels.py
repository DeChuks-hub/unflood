"""The three key numerical kernels of the finite-volume scheme.

These are the pieces you rewrite yourself in the teaching exercises (docs/LEARN.md):

1. ``hydrostatic_reconstruction``: makes the scheme well-balanced (a lake at rest stays still)
   and keeps depths non-negative at wet/dry fronts. Audusse et al. (2004).
2. ``hll_flux``: the approximate Riemann solver that gives the flux through each cell face.
   Harten, Lax and van Leer (1983), with the wave-speed estimates of Toro (2001).
3. ``cfl_time_step``: the largest stable time step for the explicit update.

Every function works element-wise on NumPy arrays of any shape (one element per face), so the
1D and 2D solvers share them. In 2D, "normal" means the direction across the face and
"tangential" the direction along it.
"""

from __future__ import annotations

import numpy as np

from ambaliya.constants import H_DRY, G


def velocity(h: np.ndarray, q: np.ndarray, h_dry: float = H_DRY) -> np.ndarray:
    """Velocity q/h, set to zero where the cell is dry (h <= h_dry)."""
    return np.divide(q, h, out=np.zeros_like(q, dtype=float), where=h > h_dry)


def hydrostatic_reconstruction(h_l, z_l, h_r, z_r, g: float = G):
    """Reconstruct the depths on each side of a face so that a lake at rest stays at rest.

    Plain English: the face sits at the higher of the two bed levels. Each side keeps its own
    water-surface level, so its depth at the face is that level minus the face's bed, or zero
    if the water does not reach that high. Because the depths are changed, the pressure force
    also changes; each side gets back the difference as a correction to its momentum flux.

    Equations (Audusse et al. 2004), for a face between a left cell L and a right cell R:

        z*     = max(z_L, z_R)
        h_L*   = max(0, h_L + z_L - z*)
        h_R*   = max(0, h_R + z_R - z*)
        dP_L   = g/2 (h_L^2 - h_L*^2)      added to the momentum flux leaving L
        dP_R   = g/2 (h_R^2 - h_R*^2)      added to the momentum flux entering R

    Returns ``(h_l_star, h_r_star, dp_l, dp_r)``.
    """
    z_face = np.maximum(z_l, z_r)
    h_l_star = np.maximum(0.0, h_l + z_l - z_face)
    h_r_star = np.maximum(0.0, h_r + z_r - z_face)
    dp_l = 0.5 * g * (h_l * h_l - h_l_star * h_l_star)
    dp_r = 0.5 * g * (h_r * h_r - h_r_star * h_r_star)
    return h_l_star, h_r_star, dp_l, dp_r


def hll_flux(h_l, u_l, v_l, h_r, u_r, v_r, g: float = G, h_dry: float = H_DRY):
    """HLL approximate Riemann solver for the shallow-water equations.

    Plain English: when two different water states meet at a face, two waves leave it, one
    moving left at speed S_L and one moving right at speed S_R. HLL ignores the detail between
    them and replaces it with one averaged state. If both waves move right (S_L >= 0), the face
    simply sees the left state's flux; if both move left (S_R <= 0), the right state's flux;
    otherwise the HLL average below, which conserves mass and momentum exactly.

    Physical flux in the face-normal direction, for U = (h, hu, hv):

        F(U) = (hu,  hu^2 + g h^2 / 2,  huv)

    HLL flux (Harten, Lax and van Leer 1983; Toro 2009, ch. 10):

        F_HLL = (S_R F_L - S_L F_R + S_L S_R (U_R - U_L)) / (S_R - S_L)

    Wave-speed estimates (Toro 2001), with c = sqrt(g h):

        both wet:   u* = (u_L + u_R)/2 + c_L - c_R
                    c* = (c_L + c_R)/2 + (u_L - u_R)/4
                    S_L = min(u_L - c_L, u* - c*),   S_R = max(u_R + c_R, u* + c*)
        right dry:  S_L = u_L - c_L,    S_R = u_L + 2 c_L      (front of water on a dry bed)
        left dry:   S_L = u_R - 2 c_R,  S_R = u_R + c_R
        both dry:   no flux

    Arguments are the reconstructed depths and the velocities (normal u, tangential v) on each
    side of the face. Returns ``(f_h, f_hu, f_hv, s_l, s_r)``; the speeds feed the time step.
    """
    c_l = np.sqrt(g * h_l)
    c_r = np.sqrt(g * h_r)
    wet_l = h_l > h_dry
    wet_r = h_r > h_dry
    both_wet = wet_l & wet_r
    both_dry = ~(wet_l | wet_r)

    u_star = 0.5 * (u_l + u_r) + c_l - c_r
    c_star = 0.5 * (c_l + c_r) + 0.25 * (u_l - u_r)
    s_l = np.where(
        both_wet,
        np.minimum(u_l - c_l, u_star - c_star),
        np.where(wet_l, u_l - c_l, u_r - 2.0 * c_r),
    )
    s_r = np.where(
        both_wet,
        np.maximum(u_r + c_r, u_star + c_star),
        np.where(wet_r, u_r + c_r, u_l + 2.0 * c_l),
    )
    s_l = np.where(both_dry, 0.0, s_l)
    s_r = np.where(both_dry, 0.0, s_r)

    # Physical fluxes of the two states.
    q_l = h_l * u_l
    q_r = h_r * u_r
    f_l = (q_l, q_l * u_l + 0.5 * g * h_l * h_l, q_l * v_l)
    f_r = (q_r, q_r * u_r + 0.5 * g * h_r * h_r, q_r * v_r)
    w_l = (h_l, q_l, h_l * v_l)  # conserved variables
    w_r = (h_r, q_r, h_r * v_r)

    span = s_r - s_l
    inv_span = np.divide(1.0, span, out=np.zeros_like(span, dtype=float), where=span > 0.0)
    take_left = s_l >= 0.0
    take_right = s_r <= 0.0

    out = []
    for fl, fr, wl, wr in zip(f_l, f_r, w_l, w_r, strict=True):
        f_star = (s_r * fl - s_l * fr + s_l * s_r * (wr - wl)) * inv_span
        f = np.where(take_left, fl, np.where(take_right, fr, f_star))
        out.append(np.where(both_dry, 0.0, f))
    return out[0], out[1], out[2], s_l, s_r


def cfl_time_step(s_l, s_r, dx: float, cfl: float) -> float:
    """Largest stable time step from the fastest wave speed at any face.

    Plain English: in one step, no wave may travel further than a fraction (the Courant number)
    of a cell; otherwise information would skip cells and the update becomes unstable.

        dt = CFL * dx / max_faces(|S_L|, |S_R|)

    We take the speeds from the Riemann solver at the faces, not |u| + sqrt(g h) at the cells,
    because a front running onto a dry bed moves at u + 2 sqrt(g h): twice the usual estimate.
    A cell-based step can then let an isolated wet cell lose more water than it holds (see
    docs/LEARN.md, "Why face speeds"). Returns ``inf`` when nothing moves (an all-dry domain).
    """
    s_max = max(float(np.max(np.abs(s_l), initial=0.0)), float(np.max(np.abs(s_r), initial=0.0)))
    if s_max <= 0.0:
        return np.inf
    return cfl * dx / s_max
