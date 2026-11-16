"""Manning bed friction, applied semi-implicitly after the flux update."""

from __future__ import annotations

import numpy as np

from ambaliya.constants import H_DRY, G


def manning_friction(h, hu, hv, n, dt: float, g: float = G, h_dry: float = H_DRY):
    """Apply Manning friction over one time step and return the new ``(hu, hv)``.

    The friction source in the momentum equations is

        d(hu)/dt = -g n^2 u |V| / h^(1/3) = -g n^2 |V| / h^(4/3) * (hu),    |V| = sqrt(u^2 + v^2)

    Treated explicitly, this is unstable in very shallow water, where |V|/h^(4/3) is huge. The
    point-implicit (semi-implicit) form evaluates the unknown momentum at the new time level
    and the coefficient at the old one:

        (hu)^{n+1} = (hu)* / (1 + dt g n^2 |V*| / h^(4/3))

    The divisor is always >= 1, so friction can only slow the flow; it can never reverse it,
    whatever the time step. Dry cells (h <= h_dry) get zero momentum. ``hv`` may be ``None``
    for 1D.
    """
    wet = h > h_dry
    safe_h = np.where(wet, h, 1.0)
    if hv is None:
        speed = np.abs(hu) / safe_h
    else:
        speed = np.sqrt(hu * hu + hv * hv) / safe_h
    h43 = safe_h * np.cbrt(safe_h)  # h^(4/3)
    factor = 1.0 + dt * g * (n * n) * speed / h43
    hu_new = np.where(wet, hu / factor, 0.0)
    hv_new = None if hv is None else np.where(wet, hv / factor, 0.0)
    return hu_new, hv_new
