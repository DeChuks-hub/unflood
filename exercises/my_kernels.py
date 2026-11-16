"""YOUR implementation of the three key kernels. Work through docs/LEARN.md first.

Rules of the exercise:
* Do not open src/ambaliya/kernels.py until all your tests pass. The equations you need are in
  the docstrings below and in docs/LEARN.md.
* Work element-wise with NumPy (np.maximum, np.where, np.sqrt...), no Python loops: every
  argument is an array with one entry per cell face.
* Check yourself as you go:
      .venv\\Scripts\\python -m pytest tests/test_exercises.py -k reconstruction
      .venv\\Scripts\\python -m pytest tests/test_exercises.py -k hll
      .venv\\Scripts\\python -m pytest tests/test_exercises.py -k cfl
  and finally the whole verification suite running on YOUR kernels:
      .venv\\Scripts\\python -m pytest --kernels=mine
* When everything passes, your versions replace the reference ones in src/ambaliya/kernels.py
  (docs/LEARN.md, "Swapping your kernels in").
"""

from __future__ import annotations

import numpy as np  # noqa: F401  (you will need it)

G = 9.81
H_DRY = 1e-6


def hydrostatic_reconstruction(h_l, z_l, h_r, z_r, g: float = G):
    """Reconstruct the depths on each side of a face so that a lake at rest stays at rest.

    For a face between a left cell L and a right cell R:

        z*   = max(z_L, z_R)
        h_L* = max(0, h_L + z_L - z*)
        h_R* = max(0, h_R + z_R - z*)
        dP_L = g/2 (h_L^2 - h_L*^2)
        dP_R = g/2 (h_R^2 - h_R*^2)

    Return ``(h_l_star, h_r_star, dp_l, dp_r)``.

    Hint: compute h*h rather than h**2 if you want your answers to match the reference
    bit for bit (both are fine for the tests here).
    """
    raise NotImplementedError("your turn: hydrostatic reconstruction")


def hll_flux(h_l, u_l, v_l, h_r, u_r, v_r, g: float = G, h_dry: float = H_DRY):
    """HLL flux across a face, for U = (h, hu, hv) with u normal and v tangential to the face.

        F(U)  = (h u,  h u^2 + g h^2 / 2,  h u v)
        F_HLL = (S_R F_L - S_L F_R + S_L S_R (U_R - U_L)) / (S_R - S_L)

        the face flux is F_L if S_L >= 0, F_R if S_R <= 0, F_HLL otherwise.

    Wave speeds (c = sqrt(g h)); a side is "wet" when its depth is above h_dry:

        both wet:   u* = (u_L + u_R)/2 + c_L - c_R
                    c* = (c_L + c_R)/2 + (u_L - u_R)/4
                    S_L = min(u_L - c_L, u* - c*),   S_R = max(u_R + c_R, u* + c*)
        right dry:  S_L = u_L - c_L,    S_R = u_L + 2 c_L
        left dry:   S_L = u_R - 2 c_R,  S_R = u_R + c_R
        both dry:   S_L = S_R = 0 and every flux is 0

    Return ``(f_h, f_hu, f_hv, s_l, s_r)``.

    Hints: build each case with np.where; guard the division when S_R - S_L is 0.
    """
    raise NotImplementedError("your turn: HLL flux")


def cfl_time_step(s_l, s_r, dx: float, cfl: float) -> float:
    """The largest stable time step:

        dt = cfl * dx / max over all faces of max(|S_L|, |S_R|)

    Return ``np.inf`` when every speed is zero (nothing moves). Return a Python float.
    """
    raise NotImplementedError("your turn: CFL time step")
