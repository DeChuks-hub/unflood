"""Download the Sentinel-1 VV windows over the Lokoja domain (approved by the user, 15 Nov 2026).

Six scenes from Microsoft Planetary Computer (no account): four flood-season dates and two
dry-season references. Only the window covering the domain is read (partial HTTP reads).

    .venv/Scripts/python scripts/fetch_sentinel1.py
"""

from __future__ import annotations

import json
import sys
import time

from ambaliya import lokoja
from ambaliya.data import sentinel1


def main(dates: list[str]) -> int:
    box = lokoja.base_grid().lonlat_bounds(margin=0.02)
    print(f"domain window (lon/lat): {[round(v, 3) for v in box]}")
    total = 0
    for day in dates or lokoja.S1_DRY_DATES + lokoja.S1_FLOOD_DATES:
        t0 = time.perf_counter()
        item = sentinel1.search(day, *lokoja.CONFLUENCE)
        out = sentinel1.download_window(item, box)
        meta = json.loads((out / "window.json").read_text(encoding="utf-8"))
        total += meta["bytes_uncompressed"]
        print(
            f"{day}: {item['id']} window {meta['height']}x{meta['width']} px "
            f"({meta['bytes_uncompressed'] / 1e6:.0f} MB uncompressed) "
            f"in {time.perf_counter() - t0:.0f} s"
        )
    print(f"total {total / 1e6:.0f} MB uncompressed")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
