"""Boundary conditions, shared by the 1D and 2D solvers.

Kinds:

* ``Wall``: reflective, no flow through the boundary (ghost cell mirrors the normal velocity).
* ``Open``: transmissive, zero-gradient (ghost cell copies the inside cell); water leaves
  freely if the flow carries it out.
* ``Discharge``: a prescribed inflow. The mass flux through the boundary face is set exactly,
  so the volume entering the model is known to round-off (the mass-balance test relies on it).
  In 1D the value is a discharge per unit width (m^2/s); in 2D it is a total discharge (m^3/s)
  shared among the segment's cells in proportion to h^(5/3), their Manning conveyance.
* ``Stage``: a prescribed water-surface level (m); the ghost cell holds that level and the
  inside velocity.
* ``NormalDepth``: a free outflow that behaves like a uniform river reach of slope S
  downstream. Water leaves at Manning's rate q = h^(5/3) S^(1/2) / n for the inside depth h,
  so at steady state the outlet sits at the normal depth. Use it where a river leaves the
  domain: a zero-gradient ``Open`` boundary does not fix the outlet depth, and the error then
  spreads upstream over a backwater length of about h/S.

Values can be numbers or callables of time, such as a ``TimeSeries``.
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass, field

import numpy as np

from ambaliya.constants import G

SIDES = ("west", "east", "north", "south")


class TimeSeries:
    """A piecewise-linear function of time, held constant outside its range."""

    def __init__(self, times, values):
        self.times = np.asarray(times, dtype=float)
        self.values = np.asarray(values, dtype=float)
        if self.times.ndim != 1 or self.times.shape != self.values.shape:
            raise ValueError("times and values must be 1D arrays of the same length")
        if np.any(np.diff(self.times) <= 0):
            raise ValueError("times must increase strictly")

    def __call__(self, t: float) -> float:
        return float(np.interp(t, self.times, self.values))


Value = float | Callable[[float], float]


def value_at(v: Value, t: float) -> float:
    return float(v(t)) if callable(v) else float(v)


@dataclass(frozen=True)
class Wall:
    kind: str = field(default="wall", init=False)


@dataclass(frozen=True)
class Open:
    kind: str = field(default="open", init=False)


@dataclass(frozen=True)
class Discharge:
    value: Value
    kind: str = field(default="discharge", init=False)


@dataclass(frozen=True)
class Stage:
    value: Value
    kind: str = field(default="stage", init=False)


@dataclass(frozen=True)
class NormalDepth:
    slope: float
    kind: str = field(default="normal_depth", init=False)

    def __post_init__(self):
        if not self.slope > 0:
            raise ValueError("NormalDepth needs a positive slope")


BC = Wall | Open | Discharge | Stage | NormalDepth
FLUX_BCS = (Discharge, NormalDepth)  # conditions that set the boundary-face flux directly


def as_bc(bc) -> BC:
    if isinstance(bc, Wall | Open | Discharge | Stage | NormalDepth):
        return bc
    if bc == "wall":
        return Wall()
    if bc == "open":
        return Open()
    raise ValueError(f"unknown boundary condition {bc!r}")


@dataclass(frozen=True)
class Segment:
    """A run of boundary cells with a Discharge or Stage condition (2D only).

    ``start`` and ``stop`` index the cells along the side: rows for west/east, columns for
    north/south (``stop`` is exclusive, as in Python slices).
    """

    side: str
    start: int
    stop: int
    bc: Discharge | Stage | NormalDepth
    name: str = ""

    def __post_init__(self):
        if self.side not in SIDES:
            raise ValueError(f"side must be one of {SIDES}")
        if not isinstance(self.bc, Discharge | Stage | NormalDepth):
            raise TypeError("a segment needs a Discharge, Stage or NormalDepth condition")
        if not 0 <= self.start < self.stop:
            raise ValueError("need 0 <= start < stop")


@dataclass
class Boundaries2D:
    """Default condition on each side (``"wall"`` or ``"open"``) plus optional segments."""

    west: str = "wall"
    east: str = "wall"
    north: str = "wall"
    south: str = "wall"
    segments: list[Segment] = field(default_factory=list)

    def default(self, side: str) -> BC:
        return as_bc(getattr(self, side))


def inflow_face_flux(q_in, h_inside, g: float = G):
    """Mass and normal-momentum flux (per unit width) through a face carrying an inflow q_in.

    The water depth at the face is the inside cell's depth, but never less than the critical
    depth h_c = (q^2/g)^(1/3): an inflow cannot arrive faster than critical flow, and this keeps
    the momentum flux bounded when the inflow meets a dry or very shallow cell.

        h_face = max(h_inside, h_c),    momentum flux = q^2 / h_face + g h_face^2 / 2
    """
    q_in = np.asarray(q_in, dtype=float)
    h_inside = np.asarray(h_inside, dtype=float)
    h_c = np.cbrt(q_in * q_in / g)
    h_face = np.maximum(h_inside, h_c)
    adv = np.divide(q_in * q_in, h_face, out=np.zeros_like(h_face), where=h_face > 0)
    momentum = adv + 0.5 * g * h_face * h_face
    speed = np.divide(np.abs(q_in), h_face, out=np.zeros_like(h_face), where=h_face > 0)
    speed = speed + np.sqrt(g * h_face)
    return q_in, momentum, speed


def normal_depth_face_flux(h_inside, n, slope: float, g: float = G):
    """Outflow (per unit width, >= 0), momentum flux and wave speed at a NormalDepth face.

    q_out = h^(5/3) sqrt(S) / n,    momentum flux = q_out^2 / h + g h^2 / 2
    """
    h = np.maximum(np.asarray(h_inside, dtype=float), 0.0)
    n = np.broadcast_to(np.asarray(n, dtype=float), h.shape)
    if np.any(n <= 0):
        raise ValueError("NormalDepth needs a positive Manning's n at the boundary")
    q_out = np.power(h, 5.0 / 3.0) * np.sqrt(slope) / n
    adv = np.divide(q_out * q_out, h, out=np.zeros_like(h), where=h > 0)
    momentum = adv + 0.5 * g * h * h
    speed = np.divide(q_out, h, out=np.zeros_like(h), where=h > 0) + np.sqrt(g * h)
    return q_out, momentum, speed


def conveyance_weights(h_inside: np.ndarray) -> np.ndarray:
    """Share of a segment's discharge for each cell, proportional to h^(5/3) (uniform if dry)."""
    w = np.power(np.maximum(h_inside, 0.0), 5.0 / 3.0)
    total = float(w.sum())
    if total <= 0.0:
        return np.full(h_inside.shape, 1.0 / h_inside.size)
    return w / total
