"""Print a markdown table of scores for chosen runs (used for the README and the report).

.venv/Scripts/python scripts/lokoja_table.py "Uncalibrated=grid_360m_q1.00_fp1.00" ...
"""

from __future__ import annotations

import json
import sys

from ambaliya.lokoja import S1_FLOOD_DATES
from ambaliya.paths import runs_dir


def table(runs: dict[str, str], roles: dict[str, str] | None = None) -> str:
    roles = roles or {}
    head = (
        "| Configuration | "
        + " | ".join(
            f"{d[5:]}{' (' + roles[d] + ')' if d in roles else ''}" for d in S1_FLOOD_DATES
        )
        + " |"
    )
    lines = [head, "|---|" + "---|" * len(S1_FLOOD_DATES)]
    for label, run in runs.items():
        man = json.loads((runs_dir() / run / "manifest.json").read_text(encoding="utf-8"))
        cells = []
        for d in S1_FLOOD_DATES:
            s = man["outputs"].get(d)
            cells.append(f"CSI {s['csi']:.2f}, bias {s['bias']:.2f}" if s else "-")
        lines.append(f"| {label} | " + " | ".join(cells) + " |")
    return "\n".join(lines)


if __name__ == "__main__":
    pairs = dict(arg.split("=", 1) for arg in sys.argv[1:])
    print(
        table(
            pairs,
            {"2022-10-13": "calibration", "2022-10-25": "validation", "2022-11-06": "validation"},
        )
    )
