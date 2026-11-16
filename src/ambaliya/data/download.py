"""A small, careful downloader: resumable, size-checked, hashed and logged.

Every file lands under ``raw_dir()`` exactly as received. A JSON log next to the data
(``raw/downloads.json``) records the URL, size, SHA-256 and date of each file, so a run can
prove which inputs it used.
"""

from __future__ import annotations

import datetime as _dt
import hashlib
import json
import shutil
import urllib.request
from dataclasses import dataclass
from pathlib import Path

from ambaliya.paths import raw_dir

USER_AGENT = "ambaliya-data-fetch/0.1 (+open flood model research code)"
CHUNK = 1 << 20  # 1 MiB


@dataclass(frozen=True)
class Source:
    """One file to download."""

    key: str
    url: str
    dest: str  # path relative to raw_dir()
    size: int | None  # expected size in bytes (from a HEAD request), if known
    licence: str
    note: str = ""


def sha256_of(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while chunk := f.read(CHUNK):
            h.update(chunk)
    return h.hexdigest()


def _log_path() -> Path:
    return raw_dir() / "downloads.json"


def read_log() -> dict:
    p = _log_path()
    if p.exists():
        return json.loads(p.read_text(encoding="utf-8"))
    return {}


def _write_log(log: dict) -> None:
    p = _log_path()
    p.parent.mkdir(parents=True, exist_ok=True)
    tmp = p.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(log, indent=2, sort_keys=True), encoding="utf-8")
    tmp.replace(p)


def fetch(src: Source, *, verbose: bool = True) -> Path:
    """Download ``src`` into raw_dir() unless an identical copy is already there.

    Resumes a partial ``.part`` file with an HTTP Range request. Checks the final size against
    the expected size and records the SHA-256 in the download log.
    """
    dest = raw_dir() / src.dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    log = read_log()

    if dest.exists():
        if src.size is None or dest.stat().st_size == src.size:
            if src.key not in log:
                log[src.key] = _entry(src, dest)
                _write_log(log)
            if verbose:
                print(f"[skip] {src.key}: already present ({dest.stat().st_size:,} bytes)")
            return dest
        raise RuntimeError(f"{dest} exists with the wrong size; move it aside and retry")

    part = dest.with_name(dest.name + ".part")
    start = part.stat().st_size if part.exists() else 0
    req = urllib.request.Request(src.url, headers={"User-Agent": USER_AGENT})
    if start:
        req.add_header("Range", f"bytes={start}-")
    with urllib.request.urlopen(req, timeout=60) as resp:
        if start and resp.status != 206:  # server ignored the Range header: start again
            start = 0
        mode = "ab" if start else "wb"
        with open(part, mode) as out:
            done = start
            next_report = done + 50 * CHUNK
            while chunk := resp.read(CHUNK):
                out.write(chunk)
                done += len(chunk)
                if verbose and done >= next_report:
                    total = f"/{src.size:,}" if src.size else ""
                    print(f"  {src.key}: {done:,}{total} bytes", flush=True)
                    next_report = done + 50 * CHUNK

    size = part.stat().st_size
    if src.size is not None and size != src.size:
        raise RuntimeError(f"{src.key}: got {size:,} bytes, expected {src.size:,}")
    shutil.move(part, dest)
    log[src.key] = _entry(src, dest)
    _write_log(log)
    if verbose:
        print(f"[done] {src.key}: {size:,} bytes -> {dest}")
    return dest


def _entry(src: Source, dest: Path) -> dict:
    return {
        "url": src.url,
        "path": str(dest),
        "size": dest.stat().st_size,
        "sha256": sha256_of(dest),
        "licence": src.licence,
        "downloaded": _dt.datetime.now(_dt.UTC).isoformat(timespec="seconds"),
        "note": src.note,
    }
