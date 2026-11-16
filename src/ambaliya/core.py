"""The C++/OpenMP core behind the same interface as the Python reference ``Solver2D``.

    from ambaliya.core import CoreSolver2D
    s = CoreSolver2D(z, h, dx=90.0, n=n_map, boundaries=b)
    s.run(3600.0)

The pure-Python package keeps working when the extension is not built; ``available()`` says
whether it is. Boundary values must be numbers or ``TimeSeries`` (an arbitrary Python function
of time cannot be evaluated inside the C++ loop).
"""

from __future__ import annotations

import math

import numpy as np

from ambaliya.boundaries import (
    SIDES,
    Boundaries2D,
    Discharge,
    NormalDepth,
    Stage,
    TimeSeries,
    Wall,
)
from ambaliya.constants import CFL_2D, H_DRY, G
from ambaliya.kernels import velocity

try:
    from ambaliya import _core
except ImportError as exc:  # extension not built
    _core = None
    _IMPORT_ERROR = exc
else:
    _IMPORT_ERROR = None


def available() -> bool:
    return _core is not None


def import_error() -> str:
    return str(_IMPORT_ERROR) if _IMPORT_ERROR else ""


def _require():
    if _core is None:
        raise ImportError(
            "the C++ core (ambaliya._core) is not built; run `pip install -e .` with a C++ "
            f"compiler available. Original error: {_IMPORT_ERROR}"
        )
    return _core


_DEFAULT_THREADS = _core.max_threads() if _core is not None else 1


def set_num_threads(n: int) -> None:
    _require().set_num_threads(int(n))


def max_threads() -> int:
    return _require().max_threads()


def max_threads_default() -> int:
    """Thread count OpenMP chose at start-up (before any set_num_threads call)."""
    return _DEFAULT_THREADS


def openmp_version() -> int:
    return _require().openmp_version()


def _series(value) -> tuple[np.ndarray, np.ndarray]:
    if isinstance(value, TimeSeries):
        return value.times, value.values
    if callable(value):
        raise TypeError("the C++ core needs a number or a TimeSeries, not a Python function")
    return np.array([0.0]), np.array([float(value)])


class CoreSolver2D:
    """2D solver backed by the C++ core; same constructor and methods as ``Solver2D``."""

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
        schedule: str = "static",
        skip_dry: bool = True,
    ):
        """``skip_dry`` skips cells that are dry and stay dry this step (exact, see cpp/)."""
        core = _require()
        z = np.ascontiguousarray(z, dtype=float)
        h = np.ascontiguousarray(h, dtype=float)
        if z.ndim != 2 or z.shape != h.shape:
            raise ValueError("z and h must be 2D arrays of the same shape")
        hu = np.zeros_like(h) if hu is None else np.ascontiguousarray(hu, dtype=float)
        hv = np.zeros_like(h) if hv is None else np.ascontiguousarray(hv, dtype=float)
        n_full = np.ascontiguousarray(np.broadcast_to(np.asarray(n, dtype=float), h.shape))
        self.ny, self.nx = h.shape
        self.dx = float(dx)
        self.dy = float(dx if dy is None else dy)
        self.g = float(g)
        self.h_dry = float(h_dry)
        self.n = n
        self.boundaries = boundaries or Boundaries2D()
        self._s = core.Solver2D(
            z, h, hu, hv, n_full, self.dx, self.dy, float(cfl), self.g, self.h_dry
        )
        self.z = z
        for i, side in enumerate(SIDES):
            self._s.set_side(i, 0 if isinstance(self.boundaries.default(side), Wall) else 1)
        for seg in self.boundaries.segments:
            side = SIDES.index(seg.side)
            if isinstance(seg.bc, Discharge):
                self._s.add_discharge(side, seg.start, seg.stop, *_series(seg.bc.value))
            elif isinstance(seg.bc, Stage):
                self._s.add_stage(side, seg.start, seg.stop, *_series(seg.bc.value))
            elif isinstance(seg.bc, NormalDepth):
                self._s.add_normal_depth(side, seg.start, seg.stop, float(seg.bc.slope))
        self.set_schedule(schedule)
        if hasattr(self._s, "set_skip_dry"):  # older builds always compute every cell
            self._s.set_skip_dry(bool(skip_dry))

    def set_schedule(self, schedule: str) -> None:
        if schedule not in ("static", "dynamic"):
            raise ValueError("schedule must be 'static' or 'dynamic'")
        self._s.set_dynamic_schedule(schedule == "dynamic")

    # ---------------------------------------------------------------- state
    t = property(lambda self: self._s.t)
    steps = property(lambda self: self._s.steps)
    boundary_volume = property(lambda self: self._s.boundary_volume)
    clipped_volume = property(lambda self: self._s.clipped_volume)
    h = property(lambda self: self._s.h)
    hu = property(lambda self: self._s.hu)
    hv = property(lambda self: self._s.hv)
    h_max = property(lambda self: self._s.h_max)

    @property
    def u(self) -> np.ndarray:
        return velocity(self.h, self.hu, self.h_dry)

    @property
    def v(self) -> np.ndarray:
        return velocity(self.h, self.hv, self.h_dry)

    def volume(self) -> float:
        return math.fsum(self.h.ravel()) * self.dx * self.dy

    # ---------------------------------------------------------------- stepping
    def step(self, dt_max: float = math.inf, dt: float | None = None) -> float:
        return self._s.step(dt_max, 0.0 if dt is None else float(dt))

    def run(self, t_end: float, max_steps: int | None = None) -> None:
        self._s.run(float(t_end), int(max_steps or 0))

    # ---------------------------------------------------------------- checkpoints
    def get_state(self) -> dict:
        return {
            "t": self.t,
            "steps": self.steps,
            "h": self.h,
            "hu": self.hu,
            "hv": self.hv,
            "h_max": self.h_max,
            "boundary_volume": self.boundary_volume,
            "clipped_volume": self.clipped_volume,
        }

    def set_state(self, state: dict) -> None:
        self._s.set_state(
            float(state["t"]),
            int(state["steps"]),
            *(np.ascontiguousarray(state[k], dtype=float) for k in ("h", "hu", "hv", "h_max")),
            float(state["boundary_volume"]),
            float(state["clipped_volume"]),
        )
