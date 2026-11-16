"""Download the approved static data for the Lokoja case (DEMs, land cover, surface water).

Usage (from the repository root):
    .venv\\Scripts\\python scripts\\fetch_static_data.py            # everything
    .venv\\Scripts\\python scripts\\fetch_static_data.py glo30 gsw   # keys starting with these

Safe to rerun: finished files are skipped and partial files resume.
"""

from __future__ import annotations

import http.client
import sys

from ambaliya.data.download import fetch
from ambaliya.data.sources import STATIC_SOURCES


def main(argv: list[str]) -> int:
    wanted = [s for s in STATIC_SOURCES if not argv or any(s.key.startswith(a) for a in argv)]
    total = sum(s.size or 0 for s in wanted)
    print(f"{len(wanted)} files, {total / 1e6:,.0f} MB in total")
    failures = 0
    for src in wanted:
        try:
            fetch(src)
        except (OSError, RuntimeError, http.client.HTTPException) as exc:  # report, go on
            failures += 1
            print(f"[fail] {src.key}: {exc}")
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
