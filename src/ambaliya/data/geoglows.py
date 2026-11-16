"""River discharge from the GEOGLOWS ECMWF Streamflow Service (v2 retrospective simulation).

GEOGLOWS v2 routes ERA5 runoff along the TDX-Hydro river network (RAPID routing) and publishes
daily discharge for every reach from 1940 onwards. Data licence: CC BY 4.0.
API documentation: https://geoglows.ecmwf.int/documentation

This is a model output, not a gauge record: it carries the errors of ERA5 rainfall and of the
hydrological model. The report treats it as uncertain (and compares it with GloFAS if available).
"""

from __future__ import annotations

import csv
import io
import json
import urllib.request
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from ambaliya.data.download import USER_AGENT, Source, fetch
from ambaliya.paths import raw_dir

API = "https://geoglows.ecmwf.int/api/v2"


@dataclass(frozen=True)
class Reach:
    name: str
    river_id: int
    lat: float
    lon: float
    note: str


# The API's lat/lon lookup (getriverid) snaps to small side streams on these wide rivers, so the
# main-stem reaches were found on 15 Nov 2026 by scanning transects across each valley and
# keeping the reach with the largest flow (scripts/find_reaches.py). Flows quoted for 1 Oct 2022.
REACHES = [
    Reach(
        "niger_upstream",
        140651997,
        8.15,
        6.73,
        "Niger above Lokoja (18,072 m3/s on 1 Oct 2022); enters the domain's north edge",
    ),
    Reach(
        "benue_upstream",
        140745190,
        8.00,
        7.50,
        "Benue 50 km above the domain's east edge (13,990 m3/s); the nearest main-stem reach",
    ),
    Reach(
        "niger_downstream",
        140686987,
        7.55,
        6.73,
        "Niger below the confluence (33,187 m3/s); a mass-balance check on the two inflows",
    ),
]


def get_river_id(lat: float, lon: float) -> int:
    """Nearest GEOGLOWS river reach to a point."""
    url = f"{API}/getriverid?lat={lat}&lon={lon}"
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(req, timeout=60) as resp:
        data = json.loads(resp.read().decode("utf-8"))
    return int(data["river_id"])


def retrospective_source(name: str, river_id: int, start: str, end: str) -> Source:
    """Download description for a reach's daily retrospective discharge (dates as YYYYMMDD)."""
    return Source(
        key=f"geoglows_{name}_{river_id}_{start}_{end}",
        url=f"{API}/retrospectivedaily/{river_id}?format=csv&start_date={start}&end_date={end}",
        dest=f"geoglows/{name}_{river_id}_{start}_{end}.csv",
        size=None,
        licence="CC BY 4.0 (GEOGLOWS ECMWF Streamflow Service)",
        note=f"GEOGLOWS v2 retrospective daily discharge, river_id {river_id}",
    )


def fetch_reach(reach: Reach, start: str = "19900101", end: str = "20231231") -> Path:
    return fetch(retrospective_source(reach.name, reach.river_id, start, end))


def read_csv(path: Path):
    """Return (dates as numpy datetime64[D], discharge in m^3/s) from a GEOGLOWS CSV file."""
    text = Path(path).read_text(encoding="utf-8")
    rows = list(csv.reader(io.StringIO(text)))
    header, body = rows[0], [r for r in rows[1:] if r]
    t_col = 0
    q_col = 1 if len(header) > 1 else 0
    dates = np.array([r[t_col][:10] for r in body], dtype="datetime64[D]")
    q = np.array([float(r[q_col]) for r in body])
    return dates, q


def find_csv(reach: Reach) -> Path:
    matches = sorted((raw_dir() / "geoglows").glob(f"{reach.name}_{reach.river_id}_*.csv"))
    if not matches:
        raise FileNotFoundError(
            f"no GEOGLOWS file for {reach.name}; run scripts/fetch_discharge.py"
        )
    return matches[-1]


def reach(name: str) -> Reach:
    return next(r for r in REACHES if r.name == name)
