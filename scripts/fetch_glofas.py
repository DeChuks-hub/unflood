"""Download GloFAS 2022 discharge for the Lokoja reaches (needs your EWDS account).

Before the first run: create the free EWDS account, accept the CEMS-FLOODS licence on the
cems-glofas-historical dataset page, and write %USERPROFILE%\\.cdsapirc yourself (see
src/ambaliya/data/glofas.py). Then:

    .venv/Scripts/python scripts/fetch_glofas.py

It prints the GloFAS and GEOGLOWS discharge side by side for the Sentinel-1 dates.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

from ambaliya.data import geoglows, glofas
from ambaliya.lokoja import S1_FLOOD_DATES


def main() -> int:
    rc = Path.home() / ".cdsapirc"
    if not rc.exists():
        print(f"{rc} not found: create the EWDS account and write it first (see the docstring)")
        return 1
    path = glofas.fetch()
    print(f"saved {path} ({path.stat().st_size / 1e6:.1f} MB)")
    for reach in geoglows.REACHES:
        d_gf, q_gf, cell = glofas.series_near(path, reach.lon, reach.lat)
        d_gg, q_gg = geoglows.read_csv(geoglows.find_csv(reach))
        print(f"{reach.name}: GloFAS cell {cell}")
        for day in S1_FLOOD_DATES:
            day64 = np.datetime64(day)
            a = q_gf[d_gf == day64]
            b = q_gg[d_gg == day64]
            if a.size and b.size:
                print(f"  {day}: GloFAS {a[0]:8.0f}  GEOGLOWS {b[0]:8.0f} m3/s")
    return 0


if __name__ == "__main__":
    sys.exit(main())
