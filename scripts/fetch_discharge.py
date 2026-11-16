"""Download GEOGLOWS v2 daily discharge (1990-2023) for the three Lokoja reaches.

Approved by the user on 15 Nov 2026 (about 1.5 MB in total, CC BY 4.0).
    .venv/Scripts/python scripts/fetch_discharge.py
"""

from __future__ import annotations

import numpy as np

from ambaliya.data import geoglows


def main() -> int:
    for reach in geoglows.REACHES:
        path = geoglows.fetch_reach(reach)
        dates, q = geoglows.read_csv(path)
        y2022 = (dates >= np.datetime64("2022-01-01")) & (dates <= np.datetime64("2022-12-31"))
        peak = dates[y2022][q[y2022].argmax()]
        print(
            f"{reach.name} ({reach.river_id}): {len(q)} days, {dates[0]}..{dates[-1]}; "
            f"mean {q.mean():.0f} m3/s; 2022 peak {q[y2022].max():.0f} m3/s on {peak}"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
