"""1D finite-volume shallow-water solver (Python reference).

One time step, for cells i = 0..N-1 of width dx:

1. Add one ghost cell at each end from the boundary conditions.
2. At every face, reconstruct the depths (hydrostatic reconstruction), then compute the HLL
   flux of the reconstructed states.
3. Choose dt from the fastest wave at any face (CFL condition).
4. Update each cell from the difference of its two face fluxes:

       h_i  <- h_i  - dt/dx (F_h[i+1/2]  - F_h[i-1/2])
       q_i  <- q_i  - dt/dx (F_q^-[i+1/2] - F_q^+[i-1/2])

   where F_q^- and F_q^+ are the momentum flux plus the pressure correction of the cell on
   the left and on the right of the face. The bed-slope source term lives in those
   corrections, which is what makes a lake at rest stay at rest.
5. Apply Manning friction semi-implicitly; zero the momentum of dry cells.
"""

from __future__ import annotations

import math

import numpy as np

from ambaliya.boundaries import (
    BC,
    Discharge,
    NormalDepth,
    Open,
    Stage,
    Wall,
    as_bc,
    inflow_face_flux,
    normal_depth_face_flux,
    value_at,
)
from ambaliya.constants import CFL_1D, H_DRY, G
from ambaliya.friction import manning_friction
from ambaliya.kernels import cfl_time_step, hll_flux, hydrostatic_reconstruction, velocity


class Solver1D:
    """First-order, well-balanced, positivity-preserving 1D shallow-water solver.

    Parameters
    ----------
    z, h, q : arrays of length N
        Bed elevation (m), depth (m) and discharge per unit width q = h u (m^2/s) per cell.
    dx : float
        Cell width (m).
    n : float or array
        Manning's roughness coefficient (s/m^(1/3)); 0 means frictionless.
    left, right : boundary condition
        ``"wall"``, ``"open"``, ``Discharge``, ``Stage`` or ``NormalDepth``.
    """

    def __init__(
        self,
        z,
        h,
        q=None,
        *,
        dx: float,
        n=0.0,
        left="wall",
        right="wall",
        cfl: float = CFL_1D,
        g: float = G,
        h_dry: float = H_DRY,
    ):
        self.z = np.array(z, dtype=float)
        self.h = np.array(h, dtype=float)
        self.q = np.zeros_like(self.h) if q is None else np.array(q, dtype=float)
        if not (self.z.shape == self.h.shape == self.q.shape) or self.h.ndim != 1:
            raise ValueError("z, h and q must be 1D arrays of the same length")
        if np.any(self.h < 0):
            raise ValueError("depths must be non-negative")
        self.dx = float(dx)
        self.n = n
        self.left: BC = as_bc(left)
        self.right: BC = as_bc(right)
        self.cfl = float(cfl)
        self.g = float(g)
        self.h_dry = float(h_dry)
        self.t = 0.0
        self.steps = 0
        self.boundary_volume = 0.0  # net volume in through the boundaries, per unit width (m^2)
        self.clipped_volume = 0.0  # volume added by clipping round-off negatives (should be ~0)

    # ------------------------------------------------------------------ diagnostics
    @property
    def u(self) -> np.ndarray:
        return velocity(self.h, self.q, self.h_dry)

    def volume(self) -> float:
        """Water volume per unit width (m^2), summed accurately."""
        return math.fsum(self.h) * self.dx

    # ------------------------------------------------------------------ one step
    def _ghost(self, bc: BC, h_in, q_in, z_in, t: float):
        """Ghost state (h, q, z) beyond a boundary."""
        if isinstance(bc, Wall | Discharge | NormalDepth):  # flux BCs are overwritten later
            return h_in, -q_in, z_in
        if isinstance(bc, Open):
            return h_in, q_in, z_in
        if isinstance(bc, Stage):
            h_g = max(0.0, value_at(bc.value, t) - z_in)
            u_in = q_in / h_in if h_in > self.h_dry else 0.0
            return h_g, h_g * u_in, z_in
        raise TypeError(bc)

    def fluxes(self):
        """Face fluxes for the current state.

        Returns ``(f_h, f_q_left, f_q_right, s_l, s_r)`` on the N+1 faces, where f_q_left is the
        momentum flux seen by the cell on the left of each face and f_q_right by the one on
        the right.
        """
        h, q, z, t = self.h, self.q, self.z, self.t
        gl = self._ghost(self.left, h[0], q[0], z[0], t)
        gr = self._ghost(self.right, h[-1], q[-1], z[-1], t)
        hp = np.concatenate(([gl[0]], h, [gr[0]]))
        qp = np.concatenate(([gl[1]], q, [gr[1]]))
        zp = np.concatenate(([gl[2]], z, [gr[2]]))

        h_l, h_r = hp[:-1], hp[1:]
        z_l, z_r = zp[:-1], zp[1:]
        u_l = velocity(h_l, qp[:-1], self.h_dry)
        u_r = velocity(h_r, qp[1:], self.h_dry)

        h_ls, h_rs, dp_l, dp_r = hydrostatic_reconstruction(h_l, z_l, h_r, z_r, self.g)
        zeros = np.zeros_like(h_ls)
        f_h, f_q, _, s_l, s_r = hll_flux(h_ls, u_l, zeros, h_rs, u_r, zeros, self.g, self.h_dry)
        f_q_left = f_q + dp_l
        f_q_right = f_q + dp_r

        # Flux conditions replace the boundary-face flux, so boundary volumes are exact.
        # sign = +1 where "into the domain" is +x (left end), -1 at the right end.
        for bc, face, sign in ((self.left, 0, 1.0), (self.right, -1, -1.0)):
            if isinstance(bc, Discharge):
                mass, mom, speed = inflow_face_flux(value_at(bc.value, t), h[face], self.g)
                inward = float(mass)
            elif isinstance(bc, NormalDepth):
                n_b = np.asarray(self.n)[face] if np.ndim(self.n) else self.n
                mass, mom, speed = normal_depth_face_flux(h[face], n_b, bc.slope, self.g)
                inward = -float(mass)
            else:
                continue
            f_h[face] = sign * inward
            f_q_left[face] = float(mom)
            f_q_right[face] = float(mom)
            s_l[face] = -float(speed)
            s_r[face] = float(speed)
        return f_h, f_q_left, f_q_right, s_l, s_r

    def step(self, dt_max: float = np.inf, dt: float | None = None) -> float:
        """Advance one time step and return its length.

        ``dt_max`` caps the step (to land exactly on output times); ``dt`` forces a fixed step
        (used in tests that compare solvers step by step).
        """
        f_h, f_ql, f_qr, s_l, s_r = self.fluxes()
        if dt is None:
            dt = cfl_time_step(s_l, s_r, self.dx, self.cfl)
        dt = min(dt, dt_max)
        if not math.isfinite(dt) or dt <= 0:
            raise RuntimeError("no finite time step: the domain is still and no dt_max was given")

        r = dt / self.dx
        h_new = self.h - r * (f_h[1:] - f_h[:-1])
        q_new = self.q - r * (f_ql[1:] - f_qr[:-1])
        self.boundary_volume += dt * (f_h[0] - f_h[-1])

        neg = h_new < 0.0
        if np.any(neg):  # round-off only; a correct time step keeps h >= 0
            self.clipped_volume -= float(h_new[neg].sum()) * self.dx
            h_new[neg] = 0.0

        if np.any(np.asarray(self.n) > 0):
            q_new, _ = manning_friction(h_new, q_new, None, self.n, dt, self.g, self.h_dry)
        else:
            q_new = np.where(h_new > self.h_dry, q_new, 0.0)

        self.h, self.q = h_new, q_new
        self.t += dt
        self.steps += 1
        return dt

    def run(self, t_end: float, max_steps: int | None = None) -> None:
        """Advance until ``t_end``, landing on it exactly."""
        while self.t < t_end:
            remaining = t_end - self.t
            dt = self.step(dt_max=remaining)
            if dt >= remaining:
                self.t = t_end
            if max_steps is not None and self.steps >= max_steps:
                break
