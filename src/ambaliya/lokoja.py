"""The real case: the 2022 flood at Lokoja, where the Niger and the Benue meet.

Domain (chosen on 15 Nov 2026 from the DEM and the JRC surface-water map):

* the Niger enters through the north edge (8.20 N), where its valley is about 8 km wide;
* the Benue enters through the east edge (7.05 E), where its valley is about 9 km wide;
* the joined river leaves through the south edge (7.50 N), 30 km below Lokoja;
* the west edge (6.55 E) stays on high ground along its whole length.

The grid is in UTM zone 32N (EPSG:32632), with edges on multiples of 360 m so that the 30, 90,
180 and 360 m grids nest exactly. Everything here is derived from the raw files by code, and
cached under processed/lokoja/.
"""

from __future__ import annotations

import datetime as dt
import glob
import json
import os
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from ambaliya.boundaries import Boundaries2D, Discharge, NormalDepth, Segment, TimeSeries
from ambaliya.geo import Grid
from ambaliya.paths import processed_dir, raw_dir

CRS = "EPSG:32632"
DOMAIN_LONLAT = (6.55, 7.50, 7.05, 8.20)  # west, south, east, north
ALIGN = 360.0
LOKOJA = (6.7333, 7.8023)  # lon, lat of the town (approximate)
CONFLUENCE = (6.765, 7.795)

# Sentinel-1A, relative orbit 30, ascending pass at about 17:46 UTC (18:46 local time).
S1_FLOOD_DATES = ["2022-09-19", "2022-10-13", "2022-10-25", "2022-11-06"]
S1_DRY_DATES = ["2022-02-15", "2022-03-11"]
S1_TIME_UTC = "17:46"

# Modelling choices (see docs/METHOD.md and docs/decisions.md).
RIVER_OCCURRENCE = 75  # JRC occurrence (%) above which a cell is the low-water river channel
PERMANENT_OCCURRENCE = 50  # ... above which water is "normal", excluded from flood scores
# JRC Global Surface Water v1.5 (1984-2024). v1.4, used until 21 Nov 2026, is deprecated: JRC
# says its occurrence layer was not processed consistently (docs/DATA.md).
GSW_OCCURRENCE = "gsw/occurrence_0E_10N_v1_5_2024.tif"
FLOODABLE_HEIGHT = 15.0  # cells higher than this above the nearest river are not scored (m)
VALLEY_HEIGHT = 12.0  # boundary cells this close to the river level form the in/outflows (m)
DOWNSTREAM_SLOPE = 1.5e-4  # water-surface slope of the Niger below Lokoja, from the DEM
FLOODED_DEPTH = 0.10  # simulated depth (m) above which a cell counts as flooded

# Manning's n for ESA WorldCover classes, from the ranges in Chow (1959), Table 5-6
# (verify before citing). Multiplied by the calibrated factor.
MANNING_BY_CLASS = {
    10: 0.10,  # tree cover
    20: 0.07,  # shrubland
    30: 0.035,  # grassland
    40: 0.04,  # cropland
    50: 0.10,  # built-up
    60: 0.03,  # bare / sparse vegetation
    70: 0.03,  # snow and ice (absent here)
    80: 0.03,  # permanent water bodies (river channel)
    90: 0.05,  # herbaceous wetland
    95: 0.12,  # mangroves (absent here)
    100: 0.035,  # moss and lichen (absent here)
}
CHANNEL_MANNING = 0.03
CHANNEL_MIN_WIDTH = 1000.0  # m; the Niger's low-water channel is about 1-1.3 km wide here


def base_grid() -> Grid:
    """The domain on its coarsest aligned grid (360 m); refine with ``grid(dx)``."""
    return Grid.from_lonlat_box(*DOMAIN_LONLAT, crs=CRS, align=ALIGN)


def grid(dx: float) -> Grid:
    if ALIGN % dx:
        raise ValueError(f"dx must divide {ALIGN} m (e.g. 30, 45, 60, 90, 120, 180 or 360 m)")
    return base_grid().with_resolution(dx)


def calibrated_runs(calibration_grid: Path) -> dict[str, str]:
    """Run names of the calibrated setting at 360, 180 and 90 m, from the grid search's JSON
    (the names scripts/make_all.py gives them)."""
    best = json.loads(Path(calibration_grid).read_text(encoding="utf-8"))["best"]
    q, fp = best["q_mult"], best["fp_mult"]
    return {
        "calibrated_360": best["run"],
        "calibrated_180": f"calibrated_180m_q{q:.2f}_fp{fp:.2f}",
        "calibrated_90": f"calibrated_90m_q{q:.2f}_fp{fp:.2f}",
    }


def cache_dir() -> Path:
    d = processed_dir() / "lokoja"
    d.mkdir(parents=True, exist_ok=True)
    return d


def _save_atomic(path: Path, write) -> None:
    """Write ``path`` through a temporary file and a rename, so that runs started in parallel
    never read a half-written cache. If another run got there first, its copy is kept."""
    tmp = path.with_name(f"{path.stem}.{os.getpid()}.tmp{path.suffix}")
    write(tmp)
    try:
        os.replace(tmp, path)
    except PermissionError:  # Windows: the other run's copy is open for reading
        tmp.unlink(missing_ok=True)


# --------------------------------------------------------------------- raw data on 30 m
def _glo30_tiles() -> list[str]:
    return sorted(glob.glob(str(raw_dir() / "glo30" / "*.tif")))


def _fabdem_tiles() -> list[str]:
    zip_path = (raw_dir() / "fabdem" / "N00E000-N10E010_FABDEM_V1-2.zip").as_posix()
    return [
        f"zip://{zip_path}!{t}_FABDEM_V1-2.tif"
        for t in ("N07E006", "N07E007", "N08E006", "N08E007")
    ]


def static_30m() -> dict[str, np.ndarray]:
    """DEMs, surface-water occurrence and land cover on the 30 m grid (cached)."""
    from ambaliya import geo

    path = cache_dir() / "static_30m.npz"
    if path.exists():
        return dict(np.load(path))
    g = grid(30)
    out = {
        "glo30": geo.warp_to_grid(_glo30_tiles(), g, resampling="average"),
        "fabdem": geo.warp_to_grid(_fabdem_tiles(), g, resampling="average"),
        "occurrence": geo.warp_to_grid(raw_dir() / GSW_OCCURRENCE, g, resampling="average"),
        "landcover": geo.warp_to_grid(
            raw_dir() / "worldcover" / "ESA_WorldCover_10m_2021_v200_N06E006_Map.tif",
            g,
            resampling="mode",
            dtype="uint8",
        ),
    }
    out["occurrence"] = np.where(out["occurrence"] > 100, 0, out["occurrence"])
    _save_atomic(path, lambda p: np.savez_compressed(p, **out))
    return out


# --------------------------------------------------------------------- observations
def s1_item_id(day: str) -> str:
    matches = glob.glob(str(raw_dir() / "s1" / f"S1A_IW_GRDH_1SDV_{day.replace('-', '')}T*"))
    if len(matches) != 1:
        raise FileNotFoundError(f"no Sentinel-1 window for {day}; run scripts/fetch_sentinel1.py")
    return Path(matches[0]).name


def observations_30m() -> dict:
    """Backscatter, water and flood maps on the 30 m grid for every Sentinel-1 date (cached)."""
    from ambaliya import floodmap
    from ambaliya.data import sentinel1 as s1

    path = cache_dir() / "observations_30m.npz"
    meta_path = cache_dir() / "observations_30m.json"
    if path.exists() and meta_path.exists():
        return {
            "arrays": dict(np.load(path)),
            "meta": json.loads(meta_path.read_text(encoding="utf-8")),
        }
    st = static_30m()
    g = grid(30)
    river = st["occurrence"] >= RIVER_OCCURRENCE
    region = floodmap.height_above_river(st["fabdem"], river) < FLOODABLE_HEIGHT
    arrays = {"region": region}
    meta = {
        "thresholds_db": {},
        "river_occurrence": RIVER_OCCURRENCE,
        "floodable_height": FLOODABLE_HEIGHT,
    }
    for day in S1_DRY_DATES + S1_FLOOD_DATES:
        iid = s1_item_id(day)
        dn, lines, pixels, _ = s1.load_window(iid)
        d = s1.scene_dir(iid)
        sigma0 = s1.calibrate(
            dn, (d / "calibration-vv.xml").read_text(encoding="utf-8"), lines, pixels
        )
        geo_grid = s1.parse_geolocation((d / "annotation-vv.xml").read_text(encoding="utf-8"))
        # Radar sees the surface, trees included: geocode with the surface model (GLO-30).
        db = floodmap.to_db(s1.geocode(sigma0, lines, pixels, geo_grid, g, st["glo30"]))
        db = floodmap.median_filter_db(db, 3)
        threshold = floodmap.otsu_threshold(db[region])
        key = day.replace("-", "")
        arrays[f"db_{key}"] = db.astype(np.float32)
        arrays[f"water_{key}"] = (db < threshold) & region
        meta["thresholds_db"][day] = threshold
    dry = [arrays[f"water_{d.replace('-', '')}"] for d in S1_DRY_DATES]
    permanent = (st["occurrence"] >= PERMANENT_OCCURRENCE) | np.logical_and.reduce(dry)
    arrays["permanent"] = permanent
    for day in S1_FLOOD_DATES:
        key = day.replace("-", "")
        arrays[f"flood_{key}"] = arrays[f"water_{key}"] & ~permanent
    _save_atomic(path, lambda p: np.savez_compressed(p, **arrays))
    _save_atomic(meta_path, lambda p: p.write_text(json.dumps(meta, indent=1), encoding="utf-8"))
    return {"arrays": arrays, "meta": meta}


def observed_on_grid(dx: float, day: str) -> dict[str, np.ndarray]:
    """Observed flood, permanent water and scoring mask aggregated to the model grid.

    A model cell counts as observed-flooded when at least half of its 30 m cells are.
    """
    from ambaliya.floodmap import aggregate_fraction

    obs = observations_30m()["arrays"]
    f = round(dx / 30)
    key = day.replace("-", "")
    flooded = aggregate_fraction(obs[f"flood_{key}"], f) >= 0.5
    permanent = aggregate_fraction(obs["permanent"], f) >= 0.5
    region = aggregate_fraction(obs["region"], f) >= 0.5
    return {"flooded": flooded, "permanent": permanent, "valid": region & ~permanent}


# --------------------------------------------------------------------- model inputs
def _contiguous_run(mask: np.ndarray, centre: int) -> tuple[int, int]:
    """[start, stop) of the run of True values in a 1D mask that contains (or is nearest to)
    index ``centre``."""
    idx = np.flatnonzero(mask)
    if idx.size == 0:
        raise ValueError("empty boundary mask")
    c = idx[np.argmin(np.abs(idx - centre))]
    start = c
    while start > 0 and mask[start - 1]:
        start -= 1
    stop = c + 1
    while stop < mask.size and mask[stop]:
        stop += 1
    return int(start), int(stop)


def least_cost_path(cost: np.ndarray, start: tuple[int, int], end: tuple[int, int]):
    """Cells of the cheapest 4-connected path from ``start`` to ``end`` (Dijkstra).

    Stepping into a cell costs the mean of the two cells' costs, so the path follows cheap
    cells (here: cells where water is usually present).
    """
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import dijkstra

    ny, nx = cost.shape
    idx = np.arange(ny * nx).reshape(ny, nx)
    a = np.r_[idx[:, :-1].ravel(), idx[:-1, :].ravel()]
    b = np.r_[idx[:, 1:].ravel(), idx[1:, :].ravel()]
    w = 0.5 * (cost.ravel()[a] + cost.ravel()[b])
    graph = coo_matrix((w, (a, b)), shape=(ny * nx, ny * nx)).tocsr()
    _, pred = dijkstra(graph, directed=False, indices=idx[end], return_predecessors=True)
    path = []
    node = idx[start]
    while node != idx[end]:
        if node < 0:
            raise ValueError("no path between the two cells")
        path.append(node)
        node = pred[node]
    path.append(idx[end])
    return [divmod(int(p), nx) for p in path]  # from start to end


def channel_network(
    z: np.ndarray,
    occurrence: np.ndarray,
    wide: np.ndarray,
    starts: list[tuple[int, int]],
    end: tuple[int, int],
    dx: float = 90.0,
    min_width: float = CHANNEL_MIN_WIDTH,
):
    """A hydraulically connected river channel and its water-surface level.

    The low-water channel seen by satellites (``wide``) is broken where braided reaches or
    sandbars fall below the occurrence threshold; on the model grid each gap would act as a
    weir across the river. So we trace the cheapest path along the river from each inflow
    (``starts``) to the outlet (``end``), cost = 1 + 100 (1 - occurrence), make its water
    surface fall monotonically downstream (the DEM records that surface, with noise), and join
    the satellite channel cells that touch the path. Returns (channel mask, water surface,
    paths), where each path lists its cells from the inflow to the outlet.

    The channel is also at least ``min_width`` wide around the path (cells within half that
    distance of it). A path only one cell wide is a staircase wherever the river runs diagonally
    across the grid, and water forced to turn 90 degrees at every step loses energy at each
    turn: in a controlled test a one-cell 45-degree staircase needed 32 % more depth than the
    same channel aligned with the grid (docs/decisions.md).
    """
    from scipy.ndimage import distance_transform_edt, label

    cost = 1.0 + 100.0 * (1.0 - np.clip(occurrence, 0.0, 1.0))
    on_path = np.zeros(z.shape, dtype=bool)
    surface = np.full(z.shape, np.inf)
    paths = []
    for start in starts:
        level = np.inf
        path = least_cost_path(cost, start, end)
        paths.append(path)
        for r, c in path:
            level = min(level, z[r, c])  # never rises downstream
            surface[r, c] = min(surface[r, c], level)
            on_path[r, c] = True
    band = distance_transform_edt(~on_path) * dx <= 0.5 * min_width
    lab, _ = label(wide | band)  # 4-connected pieces
    keep = np.isin(lab, np.unique(lab[on_path]))
    channel = keep & (wide | band)
    # Off-path channel cells take the level of the nearest path cell (or their own, if lower).
    _, (iy, ix) = distance_transform_edt(~on_path, return_indices=True)
    level = np.where(on_path, surface, np.minimum(z, surface[iy, ix]))
    return channel, np.where(channel, level, np.nan), paths


def burn_depth(
    q_mean: float, width: float, slope: float = DOWNSTREAM_SLOPE, n: float = CHANNEL_MANNING
) -> float:
    """Depth below the DEM's water surface that lets the channel carry its mean flow.

    The DEM records the water surface, not the river bed. Manning's equation for a wide
    channel, Q = W h^(5/3) S^(1/2) / n, inverted for h, gives the depth needed to carry the
    mean annual discharge Q at the DEM's water level.
    """
    return (n * q_mean / (width * np.sqrt(slope))) ** 0.6


@dataclass
class Case:
    """Everything the solver needs for one Lokoja run, plus the scoring masks."""

    dx: float
    dem: str
    z: np.ndarray
    n: np.ndarray
    channel: np.ndarray
    h0: np.ndarray
    segments: dict[str, tuple[str, int, int]]
    burn: dict[str, float]
    grid: Grid
    t0: dt.datetime
    hydrographs: dict[str, TimeSeries] = field(default_factory=dict)
    paths: dict[str, list[tuple[int, int]]] = field(default_factory=dict)
    surface: np.ndarray | None = None  # water level the channel was burned below (DEM's)

    def boundaries(self) -> Boundaries2D:
        segs = []
        for name, (side, a, b) in self.segments.items():
            if name == "outflow":
                segs.append(Segment(side, a, b, NormalDepth(DOWNSTREAM_SLOPE), name))
            else:
                segs.append(Segment(side, a, b, Discharge(self.hydrographs[name]), name))
        return Boundaries2D(segments=segs)

    def seconds(self, when: dt.datetime) -> float:
        return (when - self.t0).total_seconds()

    def manning(self, n_channel: float = CHANNEL_MANNING, floodplain_mult: float = 1.0):
        """Manning's n map: ``n_channel`` in the river channel, land-cover values times
        ``floodplain_mult`` elsewhere (the two calibration parameters for roughness)."""
        return np.where(self.channel, n_channel, self.n * floodplain_mult)


def hydrographs(t0: dt.datetime) -> dict[str, TimeSeries]:
    """Daily GEOGLOWS discharge as time series in seconds since ``t0``.

    Each daily mean is placed at noon of its day, the middle of the averaging period.
    """
    from ambaliya.data import geoglows

    out = {}
    for name, reach_name in (("niger", "niger_upstream"), ("benue", "benue_upstream")):
        dates, q = geoglows.read_csv(geoglows.find_csv(geoglows.reach(reach_name)))
        epoch = np.datetime64(t0.replace(tzinfo=None), "s")
        t = (dates.astype("datetime64[s]") + np.timedelta64(12, "h") - epoch).astype(float)
        out[name] = TimeSeries(t, q)
    return out


def prepare(
    dx: float,
    dem: str = "fabdem",
    burn: float | None = None,
    t0: dt.datetime = dt.datetime(2022, 8, 27, tzinfo=dt.UTC),
) -> Case:
    """Build the Lokoja case on a dx grid with the chosen DEM (``fabdem`` or ``glo30``).

    ``burn`` overrides the channel burn depth (m); by default it comes from ``burn_depth``.
    """
    from ambaliya import geo
    from ambaliya.data import geoglows

    g = grid(dx)
    src = _fabdem_tiles() if dem == "fabdem" else _glo30_tiles()
    z = geo.warp_to_grid(src, g, resampling="average")
    if np.isnan(z).any():
        raise ValueError("DEM has gaps over the domain")
    st = static_30m()
    f = round(dx / 30)
    from ambaliya.floodmap import aggregate_fraction

    wide = aggregate_fraction(st["occurrence"] >= RIVER_OCCURRENCE, f) >= 0.5
    occurrence = st["occurrence"].reshape(g.ny, f, g.nx, f).mean(axis=(1, 3)) / 100.0

    # Boundary segments: the run of valley cells around the river where it crosses each edge.
    def valley(edge_z, edge_channel):
        level = np.median(edge_z[edge_channel]) if edge_channel.any() else edge_z.min()
        mask = edge_z < level + VALLEY_HEIGHT
        centre = (
            int(np.mean(np.flatnonzero(edge_channel)))
            if edge_channel.any()
            else int(np.argmin(edge_z))
        )
        return _contiguous_run(mask, centre)

    segments = {
        "niger": ("north", *valley(z[0], wide[0])),
        "benue": ("east", *valley(z[:, -1], wide[:, -1])),
        "outflow": ("south", *valley(z[-1], wide[-1])),
    }

    # A connected channel from each inflow to the outlet, starting from the wettest edge cell.
    def wettest(side, a, b):
        if side == "north":
            return (0, a + int(np.argmax(occurrence[0, a:b])))
        if side == "east":
            return (a + int(np.argmax(occurrence[a:b, -1])), g.nx - 1)
        return (g.ny - 1, a + int(np.argmax(occurrence[-1, a:b])))

    channel, surface, paths = channel_network(
        z,
        occurrence,
        wide,
        [wettest(*segments["niger"]), wettest(*segments["benue"])],
        wettest(*segments["outflow"]),
        dx=dx,
    )

    # Manning's n from land cover (on 30 m), averaged to the model grid.
    n30 = np.full(st["landcover"].shape, 0.04)
    for cls, val in MANNING_BY_CLASS.items():
        n30[st["landcover"] == cls] = val
    n = n30.reshape(g.ny, f, g.nx, f).mean(axis=(1, 3))
    n[channel] = CHANNEL_MANNING

    # Burn the channel below its water surface: depth from the mean flow and channel width.
    q_mean = {
        name: float(np.mean(geoglows.read_csv(geoglows.find_csv(geoglows.reach(r)))[1]))
        for name, r in (
            ("niger", "niger_upstream"),
            ("benue", "benue_upstream"),
            ("downstream", "niger_downstream"),
        )
    }
    rows = channel.any(axis=1)
    width = float(channel.sum(axis=1)[rows].mean() * dx)  # mean channel width across a row (m)
    depth = burn_depth(q_mean["downstream"], max(width, dx)) if burn is None else float(burn)
    z_bed = z.copy()
    z_bed[channel] = surface[channel] - depth
    h0 = np.where(channel, depth, 0.0)  # river at the DEM's water level; floodplains dry

    case = Case(
        dx=dx,
        dem=dem,
        z=z_bed,
        n=n,
        channel=channel,
        h0=h0,
        segments=segments,
        burn={"depth": depth, "mean_width": width, **q_mean},
        grid=g,
        t0=t0,
        paths={"niger": paths[0], "benue": paths[1]},
        surface=surface,
    )
    case.hydrographs = hydrographs(t0)
    return case
