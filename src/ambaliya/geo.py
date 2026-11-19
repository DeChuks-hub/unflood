"""Model grids and raster helpers (needs the [geo] extra: rasterio).

A ``Grid`` is a north-up raster in a projected CRS with square cells. Row 0 is the north edge,
which matches the solver's convention (north = row 0, west = column 0).
"""

from __future__ import annotations

import json
from dataclasses import asdict, dataclass
from pathlib import Path

import numpy as np


@dataclass(frozen=True)
class Grid:
    crs: str  # e.g. "EPSG:32632" (UTM zone 32N)
    x0: float  # west edge (m)
    y0: float  # north edge (m)
    dx: float  # cell size (m)
    nx: int
    ny: int

    @property
    def shape(self) -> tuple[int, int]:
        return (self.ny, self.nx)

    @property
    def transform(self):
        from affine import Affine

        return Affine(self.dx, 0.0, self.x0, 0.0, -self.dx, self.y0)

    @property
    def bounds(self) -> tuple[float, float, float, float]:
        """(west, south, east, north) in the grid's CRS."""
        return (self.x0, self.y0 - self.ny * self.dx, self.x0 + self.nx * self.dx, self.y0)

    def centres(self) -> tuple[np.ndarray, np.ndarray]:
        """Cell-centre coordinates: x (nx,) and y (ny,), y decreasing with row."""
        x = self.x0 + (np.arange(self.nx) + 0.5) * self.dx
        y = self.y0 - (np.arange(self.ny) + 0.5) * self.dx
        return x, y

    def coarsen(self, factor: int) -> Grid:
        if self.nx % factor or self.ny % factor:
            raise ValueError("grid size must be divisible by the factor")
        return Grid(
            self.crs, self.x0, self.y0, self.dx * factor, self.nx // factor, self.ny // factor
        )

    def with_resolution(self, dx: float) -> Grid:
        """Same extent with cell size dx (the extent must be a multiple of dx)."""
        w, s, e, n = self.bounds
        nx, ny = round((e - w) / dx), round((n - s) / dx)
        if not (np.isclose(nx * dx, e - w) and np.isclose(ny * dx, n - s)):
            raise ValueError(f"extent is not a multiple of {dx} m")
        return Grid(self.crs, w, n, float(dx), nx, ny)

    def lonlat_bounds(self, margin: float = 0.0) -> tuple[float, float, float, float]:
        from rasterio.warp import transform_bounds

        w, s, e, n = transform_bounds(self.crs, "EPSG:4326", *self.bounds, densify_pts=21)
        return (w - margin, s - margin, e + margin, n + margin)

    def to_json(self) -> str:
        return json.dumps(asdict(self))

    @classmethod
    def from_json(cls, text: str) -> Grid:
        return cls(**json.loads(text))

    @classmethod
    def from_lonlat_box(cls, west, south, east, north, crs: str, align: float) -> Grid:
        """Smallest grid in ``crs`` covering a lon/lat box, with edges on multiples of align."""
        from rasterio.warp import transform_bounds

        w, s, e, n = transform_bounds("EPSG:4326", crs, west, south, east, north, densify_pts=21)
        w, s = np.floor(w / align) * align, np.floor(s / align) * align
        e, n = np.ceil(e / align) * align, np.ceil(n / align) * align
        return cls(
            crs, float(w), float(n), float(align), round((e - w) / align), round((n - s) / align)
        )


def warp_to_grid(
    sources, grid: Grid, resampling: str = "average", nodata=None, dtype="float64"
) -> np.ndarray:
    """Reproject one or more rasters (paths, or rasterio URIs such as zip://...) onto ``grid``.

    Later sources fill only cells that earlier ones left empty, so tiles can be mosaicked.
    """
    import rasterio
    from rasterio.enums import Resampling
    from rasterio.warp import reproject

    if isinstance(sources, str | Path):
        sources = [sources]
    fill = np.nan if np.dtype(dtype).kind == "f" else 0
    out = np.full(grid.shape, fill, dtype=dtype)
    for src_path in sources:
        with rasterio.open(src_path) as src:
            part = np.full(grid.shape, fill, dtype=dtype)
            reproject(
                source=rasterio.band(src, 1),
                destination=part,
                src_nodata=src.nodata if nodata is None else nodata,
                dst_transform=grid.transform,
                dst_crs=grid.crs,
                dst_nodata=fill,
                resampling=getattr(Resampling, resampling),
            )
        empty = np.isnan(out) if np.dtype(dtype).kind == "f" else out == 0
        out[empty] = part[empty]
    return out


def write_geotiff(path, array: np.ndarray, grid: Grid, nodata=None, tags=None) -> None:
    """Write one band; ``tags`` (dict of str) are stored as GeoTIFF metadata (credits, units)."""
    import rasterio

    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    profile = {
        "driver": "GTiff",
        "height": grid.ny,
        "width": grid.nx,
        "count": 1,
        "dtype": array.dtype.name,
        "crs": grid.crs,
        "transform": grid.transform,
        "compress": "deflate",
        "tiled": True,
        "nodata": nodata,
    }
    with rasterio.open(path, "w", **profile) as dst:
        dst.write(array, 1)
        if tags:
            dst.update_tags(**tags)


def mask_to_lonlat_polygons(mask: np.ndarray, grid: Grid, precision: int = 6) -> list[dict]:
    """GeoJSON polygons in WGS84 longitude/latitude covering the True cells of ``mask``.

    Neighbouring cells merge into one polygon; holes are kept. Coordinates are rounded to
    ``precision`` decimals (6 decimals is about 0.1 m).
    """
    from rasterio.features import shapes
    from rasterio.warp import transform_geom

    mask = np.asarray(mask, dtype=bool)
    return [
        transform_geom(grid.crs, "EPSG:4326", geom, precision=precision)
        for geom, _ in shapes(mask.astype(np.uint8), mask=mask, transform=grid.transform)
    ]


def read_geotiff(path) -> tuple[np.ndarray, Grid]:
    import rasterio

    with rasterio.open(path) as src:
        t = src.transform
        grid = Grid(src.crs.to_string(), t.c, t.f, t.a, src.width, src.height)
        return src.read(1), grid


def block_mean(a: np.ndarray, factor: int) -> np.ndarray:
    """Average non-overlapping factor x factor blocks (ignoring NaNs)."""
    ny, nx = a.shape
    b = a[: ny - ny % factor, : nx - nx % factor].reshape(
        ny // factor, factor, nx // factor, factor
    )
    return np.nanmean(b, axis=(1, 3))
