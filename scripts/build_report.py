"""Print report/report.html to report/ambaliya_report.pdf with a headless browser.

    .venv/Scripts/python scripts/build_report.py

Uses Chrome (or Edge, which ships with Windows) in headless mode with a throwaway profile, so
no extra software is needed and the user's own browser profile is never touched.
"""

from __future__ import annotations

import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CANDIDATES = [
    r"C:\Program Files\Google\Chrome\Application\chrome.exe",
    r"C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe",
    "google-chrome",
    "chromium",
]


def browser() -> str:
    for c in CANDIDATES:
        if Path(c).exists() or shutil.which(c):
            return c
    raise FileNotFoundError("no Chrome or Edge found")


def main() -> int:
    src = ROOT / "report" / "report.html"
    out = ROOT / "report" / "ambaliya_report.pdf"
    with tempfile.TemporaryDirectory() as profile:
        cmd = [
            browser(),
            "--headless=new",
            "--disable-gpu",
            "--no-pdf-header-footer",
            f"--user-data-dir={profile}",
            f"--print-to-pdf={out}",
            src.as_uri(),
        ]
        subprocess.run(cmd, check=True, capture_output=True, timeout=180)
    print(f"wrote {out} ({out.stat().st_size / 1e3:.0f} kB)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
