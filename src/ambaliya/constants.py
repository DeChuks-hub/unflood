"""Physical and numerical constants shared by the Python and C++ solvers."""

G = 9.81
"""Gravitational acceleration (m/s^2)."""

H_DRY = 1e-6
"""Depth (m) below which a cell is treated as dry: its velocity is set to zero.

This only guards against dividing by a tiny depth. It is not the threshold used to call a cell
"flooded" when comparing with satellite maps; that is a separate, larger value (see metrics.py).
"""

CFL_1D = 0.9
"""Courant number for the 1D scheme (stable and positive up to 1)."""

CFL_2D = 0.45
"""Courant number for the 2D scheme, applied per direction.

The unsplit 2D update is a convex combination of two 1D updates, each taken with twice the time
step, so dt * (a_x/dx + a_y/dy) <= 2 * 0.45 = 0.9 keeps both halves within the 1D limit.
"""
