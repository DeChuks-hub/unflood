"""How the three GEOGLOWS main-stem reaches in ambaliya.data.geoglows were found (15 Nov 2026).

The API's lat/lon lookup (getriverid) snaps points on these wide, braided rivers to small side
streams carrying a few m^3/s. So we scan a transect of points across each valley, look up each
point's reach, read one day of discharge (1 Oct 2022) and keep the reach with the largest flow.
Each probe downloads well under 1 kB.

    .venv/Scripts/python scripts/find_reaches.py
"""

from __future__ import annotations

import json
import urllib.request

from ambaliya.data.download import USER_AGENT
from ambaliya.data.geoglows import API

TRANSECTS = {
    "niger_upstream": [(8.15, 6.60 + 0.01 * k) for k in range(21)],
    "benue_upstream": [(7.90 + 0.01 * k, 7.50) for k in range(31)],
    "niger_downstream": [(7.55, 6.64 + 0.01 * k) for k in range(15)],
}


def _get(url: str) -> str:
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(req, timeout=60) as resp:
        return resp.read().decode("utf-8")


def main() -> int:
    flows: dict[int, float] = {}
    for name, points in TRANSECTS.items():
        best = (None, -1.0, None)
        for lat, lon in points:
            rid = int(json.loads(_get(f"{API}/getriverid?lat={lat:.4f}&lon={lon:.4f}"))["river_id"])
            if rid not in flows:
                text = _get(
                    f"{API}/retrospectivedaily/{rid}?format=csv"
                    "&start_date=20221001&end_date=20221001"
                )
                flows[rid] = float(text.strip().splitlines()[-1].split(",")[1])
            if flows[rid] > best[1]:
                best = (rid, flows[rid], (round(lat, 3), round(lon, 3)))
        print(f"{name}: river_id {best[0]}, {best[1]:.0f} m3/s on 1 Oct 2022, at {best[2]}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
