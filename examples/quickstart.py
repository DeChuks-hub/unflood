"""Ambaliya in a few lines: flood a valley with your own terrain, then check the water balance.

    python examples/quickstart.py      # writes quickstart.png; no data or internet needed

To flood your own terrain, replace z (bed elevation, m) and h (initial water depth, m) with
2D arrays of the same shape on a square grid of cell size dx (m). Row 0 is the north edge.
"""

import matplotlib.pyplot as plt

from ambaliya import core, demo
from ambaliya.solver2d import Solver2D

z, h = demo.valley()  # a 1.2 km valley with a reservoir at its west end, 5 m cells

# The C++/OpenMP core when it is built, else the Python reference: same interface, same answer.
Solver = core.CoreSolver2D if core.available() else Solver2D
s = Solver(z, h, dx=5.0, n=0.035)  # Manning's n = 0.035; the four edges are closed walls

v0 = s.volume()
s.run(120.0)  # two minutes after the dam breaks
print(f"{s.steps} time steps; deepest water {s.h.max():.2f} m")
print(f"relative change in water volume: {abs(s.volume() - v0) / v0:.1e} (closed walls: ~0)")

plt.imshow(s.h_max, origin="lower", cmap="Blues")
plt.colorbar(label="deepest water so far (m)")
plt.title("Dam break into a dry valley, first two minutes")
plt.savefig("quickstart.png", dpi=120)
print("wrote quickstart.png")
