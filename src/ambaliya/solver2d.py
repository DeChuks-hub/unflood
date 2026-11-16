"""2D finite-volume shallow-water solver on a uniform raster grid (Python reference).

Arrays have shape (ny, nx) and are indexed [row, column], as in a raster. "x" runs along columns
(axis 1) and "y" along rows (axis 0); ``hu`` is the momentum along +x (increasing column) and
``hv`` along +y (increasing row, which is south for a north-up raster). The sides are named as
on a north-up map: west = column 0, east = last column, north = row 0, south = last row.

One time step is the 1D step applied across both families of faces at once (unsplit):

    U <- U - dt/dx (F[i+1/2] - F[i-1/2]) - dt/dy (G[j+1/2] - G[j-1/2])

then semi-implicit Manning friction. The x- and y-faces use the same kernels: across a y-face
the "normal" velocity is v and the "tangential" one is u. This Python version is the
reference; the C++ core (ambaliya.core) implements exactly the same arithmetic.
"""

from __future__ import annotations

import math

import numpy as np

from ambaliya.boundaries import (
    Boundaries2D,
    Discharge,
    NormalDepth,
    Open,
    Stage,
    Wall,
    conveyance_weights,
    inflow_face_flux,
    normal_depth_face_flux,
    value_at,
)
from ambaliya.constants import CFL_2D, H_DRY, G
from ambaliya.friction import manning_friction
from ambaliya.kernels import cfl_time_step, hll_flux, hydrostatic_reconstruction, velocity


def _face_fluxes(h_l, hn_l, ht_l, z_l, h_r, hn_r, ht_r, z_r, g, h_dry):
    """Fluxes across one family of faces: (mass, normal momentum left/right, tangential, speeds)."""
    un_l = velocity(h_l, hn_l, h_dry)
    ut_l = velocity(h_l, ht_l, h_dry)
    un_r = velocity(h_r, hn_r, h_dry)
    ut_r = velocity(h_r, ht_r, h_dry)
    h_ls, h_rs, dp_l, dp_r = hydrostatic_reconstruction(h_l, z_l, h_r, z_r, g)
    f_h, f_n, f_t, s_l, s_r = hll_flux(h_ls, un_l, ut_l, h_rs, un_r, ut_r, g, h_dry)
    return f_h, f_n + dp_l, f_n + dp_r, f_t, s_l, s_r


class Solver2D:
    """First-order, well-balanced, positivity-preserving 2D shallow-water solver.

    Parameters
    ----------
    z, h : (ny, nx) arrays
        Bed elevation (m) and depth (m).
    hu, hv : (ny, nx) arrays, optional
        Momentum per unit width along x and y (m^2/s). Zero if omitted.
    dx, dy : float
        Cell sizes (m). ``dy`` defaults to ``dx``.
    n : float or (ny, nx) array
        Manning's roughness coefficient; 0 means frictionless.
    boundaries : Boundaries2D
        Default condition per side plus optional Discharge/Stage segments.
    """

    def __init__(
        self,
        z,
        h,
        hu=None,
        hv=None,
        *,
        dx: float,
        dy: float | None = None,
        n=0.0,
        boundaries: Boundaries2D | None = None,
        cfl: float = CFL_2D,
        g: float = G,
        h_dry: float = H_DRY,
        track_max: bool = True,
    ):
        self.z = np.array(z, dtype=float)
        self.h = np.array(h, dtype=float)
        self.hu = np.zeros_like(self.h) if hu is None else np.array(hu, dtype=float)
        self.hv = np.zeros_like(self.h) if hv is None else np.array(hv, dtype=float)
        if self.h.ndim != 2 or not (self.z.shape == self.h.shape == self.hu.shape == self.hv.shape):
            raise ValueError("z, h, hu and hv must be 2D arrays of the same shape")
        if np.any(self.h < 0):
            raise ValueError("depths must be non-negative")
        self.ny, self.nx = self.h.shape
        self.dx = float(dx)
        self.dy = float(dx if dy is None else dy)
        self.n = n if np.isscalar(n) else np.array(n, dtype=float)
        self.boundaries = boundaries or Boundaries2D()
        for seg in self.boundaries.segments:
            limit = self.ny if seg.side in ("west", "east") else self.nx
            if seg.stop > limit:
                raise ValueError(
                    f"segment {seg.name or seg.side} runs past the edge ({limit} cells)"
                )
        self.cfl = float(cfl)
        self.g = float(g)
        self.h_dry = float(h_dry)
        self.t = 0.0
        self.steps = 0
        self.boundary_volume = 0.0  # net volume in through the boundaries (m^3)
        self.clipped_volume = 0.0
        self.h_max = self.h.copy() if track_max else None

    # ------------------------------------------------------------------ diagnostics
    @property
    def u(self) -> np.ndarray:
        return velocity(self.h, self.hu, self.h_dry)

    @property
    def v(self) -> np.ndarray:
        return velocity(self.h, self.hv, self.h_dry)

    def volume(self) -> float:
        """Water volume (m^3), summed accurately."""
        return math.fsum(self.h.ravel()) * self.dx * self.dy

    # ------------------------------------------------------------------ ghost cells
    def _padded(self):
        """State and bed with one ghost cell around the domain (corners are never used)."""
        h, hu, hv, z = self.h, self.hu, self.hv, self.z
        H = np.pad(h, 1, mode="edge")
        HU = np.pad(hu, 1, mode="edge")
        HV = np.pad(hv, 1, mode="edge")
        Z = np.pad(z, 1, mode="edge")
        # Walls mirror the normal momentum; open sides keep the copied state.
        b = self.boundaries
        for side, (ghost, normal) in {
            "west": ((slice(1, -1), 0), HU),
            "east": ((slice(1, -1), -1), HU),
            "north": ((0, slice(1, -1)), HV),
            "south": ((-1, slice(1, -1)), HV),
        }.items():
            if isinstance(b.default(side), Wall):
                normal[ghost] = -normal[ghost]
        for seg in b.segments:
            idx = self._ghost_index(seg.side, seg.start, seg.stop)
            if isinstance(seg.bc, Stage):  # Discharge/NormalDepth faces are overwritten later
                inside = self._inside_index(seg)
                level = value_at(seg.bc.value, self.t)
                h_in = H[inside]
                h_g = np.maximum(0.0, level - Z[inside])
                H[idx] = h_g
                HU[idx] = h_g * velocity(h_in, HU[inside], self.h_dry)
                HV[idx] = h_g * velocity(h_in, HV[inside], self.h_dry)
        return H, HU, HV, Z

    @staticmethod
    def _ghost_index(side, start, stop):
        rows_or_cols = slice(start + 1, stop + 1)
        return {
            "west": (rows_or_cols, 0),
            "east": (rows_or_cols, -1),
            "north": (0, rows_or_cols),
            "south": (-1, rows_or_cols),
        }[side]

    @staticmethod
    def _inside_index(seg):
        rows_or_cols = slice(seg.start + 1, seg.stop + 1)
        return {
            "west": (rows_or_cols, 1),
            "east": (rows_or_cols, -2),
            "north": (1, rows_or_cols),
            "south": (-2, rows_or_cols),
        }[seg.side]

    # ------------------------------------------------------------------ fluxes
    def fluxes(self):
        """All face fluxes for the current state.

        x-faces have shape (ny, nx+1) and y-faces (ny+1, nx). For the normal momentum, ``*_lo``
        is the flux seen by the cell on the low-index side of the face and ``*_hi`` by the cell
        on the high-index side (they differ by the hydrostatic pressure corrections).
        """
        H, HU, HV, Z = self._padded()
        g, h_dry = self.g, self.h_dry
        inner = slice(1, -1)
        # x-faces: between padded columns c and c+1, rows 1..ny. Normal = hu, tangential = hv.
        fx = _face_fluxes(
            H[inner, :-1],
            HU[inner, :-1],
            HV[inner, :-1],
            Z[inner, :-1],
            H[inner, 1:],
            HU[inner, 1:],
            HV[inner, 1:],
            Z[inner, 1:],
            g,
            h_dry,
        )
        # y-faces: between padded rows r and r+1, columns 1..nx. Normal = hv, tangential = hu.
        fy = _face_fluxes(
            H[:-1, inner],
            HV[:-1, inner],
            HU[:-1, inner],
            Z[:-1, inner],
            H[1:, inner],
            HV[1:, inner],
            HU[1:, inner],
            Z[1:, inner],
            g,
            h_dry,
        )
        fx = [np.array(a) for a in fx]
        fy = [np.array(a) for a in fy]
        self._apply_flux_bcs(fx, fy)
        return fx, fy

    def _apply_flux_bcs(self, fx, fy):
        """Overwrite boundary-face fluxes of Discharge and NormalDepth segments.

        Discharge sets an exact inflow (shared among the cells by conveyance); NormalDepth lets
        water out at Manning's uniform-flow rate for each cell's depth. Either way the volume
        crossing the boundary is known exactly.
        """
        fxh, fx_lo, fx_hi, fx_t, sx_l, sx_r = fx
        fyh, fy_lo, fy_hi, fy_t, sy_l, sy_r = fy
        for seg in self.boundaries.segments:
            if not isinstance(seg.bc, Discharge | NormalDepth):
                continue
            cells = slice(seg.start, seg.stop)
            if seg.side == "west":
                inside, width = (cells, 0), self.dy
            elif seg.side == "east":
                inside, width = (cells, -1), self.dy
            elif seg.side == "north":
                inside, width = (0, cells), self.dx
            else:
                inside, width = (-1, cells), self.dx
            h_in = self.h[inside]
            if isinstance(seg.bc, Discharge):
                q_total = value_at(seg.bc.value, self.t)  # m^3/s into the domain
                q = q_total * conveyance_weights(h_in) / width  # m^2/s per cell
                mass, mom, speed = inflow_face_flux(q, h_in, self.g)
                inward = mass
            else:
                n_b = self.n if np.isscalar(self.n) else self.n[inside]
                mass, mom, speed = normal_depth_face_flux(h_in, n_b, seg.bc.slope, self.g)
                inward = -mass
            # Positive flux runs towards increasing index; west/north faces point inwards.
            sign = 1.0 if seg.side in ("west", "north") else -1.0
            if seg.side in ("west", "east"):
                face = (cells, 0 if seg.side == "west" else -1)
                fxh[face] = sign * inward
                fx_lo[face] = mom
                fx_hi[face] = mom
                fx_t[face] = 0.0
                sx_l[face], sx_r[face] = -speed, speed
            else:
                face = (0 if seg.side == "north" else -1, cells)
                fyh[face] = sign * inward
                fy_lo[face] = mom
                fy_hi[face] = mom
                fy_t[face] = 0.0
                sy_l[face], sy_r[face] = -speed, speed

    # ------------------------------------------------------------------ one step
    def time_step(self, fx, fy) -> float:
        """CFL time step: the most restrictive of the x- and y-faces."""
        return min(
            cfl_time_step(fx[4], fx[5], self.dx, self.cfl),
            cfl_time_step(fy[4], fy[5], self.dy, self.cfl),
        )

    def step(self, dt_max: float = np.inf, dt: float | None = None) -> float:
        """Advance one time step and return its length (see Solver1D.step)."""
        fx, fy = self.fluxes()
        fxh, fx_lo, fx_hi, fx_t = fx[:4]
        fyh, fy_lo, fy_hi, fy_t = fy[:4]
        if dt is None:
            dt = self.time_step(fx, fy)
        dt = min(dt, dt_max)
        if not math.isfinite(dt) or dt <= 0:
            raise RuntimeError("no finite time step: the domain is still and no dt_max was given")

        rx = dt / self.dx
        ry = dt / self.dy
        # Sum the x and y parts first, then subtract: (a + b) is symmetric, (h - a) - b is not.
        h_new = self.h - (rx * (fxh[:, 1:] - fxh[:, :-1]) + ry * (fyh[1:, :] - fyh[:-1, :]))
        hu_new = self.hu - (rx * (fx_lo[:, 1:] - fx_hi[:, :-1]) + ry * (fy_t[1:, :] - fy_t[:-1, :]))
        hv_new = self.hv - (rx * (fx_t[:, 1:] - fx_t[:, :-1]) + ry * (fy_lo[1:, :] - fy_hi[:-1, :]))

        inflow = self.dy * (math.fsum(fxh[:, 0]) - math.fsum(fxh[:, -1])) + self.dx * (
            math.fsum(fyh[0, :]) - math.fsum(fyh[-1, :])
        )
        self.boundary_volume += dt * inflow

        neg = h_new < 0.0
        if np.any(neg):  # round-off only; a correct time step keeps h >= 0
            self.clipped_volume -= float(h_new[neg].sum()) * self.dx * self.dy
            h_new[neg] = 0.0

        if np.any(np.asarray(self.n) > 0):
            hu_new, hv_new = manning_friction(h_new, hu_new, hv_new, self.n, dt, self.g, self.h_dry)
        else:
            wet = h_new > self.h_dry
            hu_new = np.where(wet, hu_new, 0.0)
            hv_new = np.where(wet, hv_new, 0.0)

        self.h, self.hu, self.hv = h_new, hu_new, hv_new
        if self.h_max is not None:
            np.maximum(self.h_max, h_new, out=self.h_max)
        self.t += dt
        self.steps += 1
        return dt

    def get_state(self) -> dict:
        """Everything needed to resume the run exactly (see ambaliya.runner)."""
        return {
            "t": self.t,
            "steps": self.steps,
            "h": self.h.copy(),
            "hu": self.hu.copy(),
            "hv": self.hv.copy(),
            "h_max": (self.h_max if self.h_max is not None else self.h).copy(),
            "boundary_volume": self.boundary_volume,
            "clipped_volume": self.clipped_volume,
        }

    def set_state(self, state: dict) -> None:
        self.t = float(state["t"])
        self.steps = int(state["steps"])
        self.h = np.array(state["h"], dtype=float)
        self.hu = np.array(state["hu"], dtype=float)
        self.hv = np.array(state["hv"], dtype=float)
        if self.h_max is not None:
            self.h_max = np.array(state["h_max"], dtype=float)
        self.boundary_volume = float(state["boundary_volume"])
        self.clipped_volume = float(state["clipped_volume"])

    def run(self, t_end: float, max_steps: int | None = None) -> None:
        """Advance until ``t_end``, landing on it exactly."""
        while self.t < t_end:
            remaining = t_end - self.t
            dt = self.step(dt_max=remaining)
            if dt >= remaining:
                self.t = t_end
            if max_steps is not None and self.steps >= max_steps:
                break


__all__ = ["Boundaries2D", "Open", "Solver2D", "Wall"]
