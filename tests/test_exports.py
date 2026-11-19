"""GIS exports: GeoTIFF metadata round trip and flood polygons in longitude/latitude."""

import json

import numpy as np
import pytest

rasterio = pytest.importorskip("rasterio")  # the [geo] extra; CI runs without it

from ambaliya import credits, geo

GRID = geo.Grid("EPSG:32632", 500_000.0, 900_000.0, 100.0, nx=6, ny=4)  # UTM 32N, 9 deg E


def test_geotiff_keeps_values_georeferencing_and_credits(tmp_path):
    a = np.arange(24, dtype=np.float32).reshape(4, 6)
    path = tmp_path / "depth.tif"
    geo.write_geotiff(path, a, GRID, tags={"LICENCE": credits.LICENCE, "CREDITS": "x"})
    back, grid = geo.read_geotiff(path)
    assert np.array_equal(back, a) and grid == GRID
    with rasterio.open(path) as src:
        assert src.tags()["LICENCE"] == credits.LICENCE


def test_polygons_cover_exactly_the_flooded_cells():
    from rasterio.warp import transform_geom

    mask = np.zeros(GRID.shape, bool)
    mask[1:3, 1:4] = True  # one block of 2 x 3 cells
    mask[0, 5] = True  # and a separate single cell
    # 9 decimals (0.1 mm) for the area check; the default 6 (0.1 m) moves a 100 m cell's area by
    # up to ~0.1 %, harmless for maps but too coarse for this test.
    polys = geo.mask_to_lonlat_polygons(mask, GRID, precision=9)
    assert len(polys) == 2
    for p in polys:
        ring = p["coordinates"][0]
        assert ring[0] == ring[-1]  # closed
        assert all(8.99 < lon < 9.01 and 8.1 < lat < 8.2 for lon, lat in ring)
    area = 0.0
    for p in polys:  # back to metres: the polygons enclose the cells' area
        x, y = np.array(transform_geom("EPSG:4326", GRID.crs, p)["coordinates"][0]).T
        area += 0.5 * abs(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1)))
    assert area == pytest.approx(7 * GRID.dx**2, rel=1e-6)
    json.dumps(polys)  # plain GeoJSON, serialisable


def test_credits_carry_the_wording_the_providers_ask_for():
    text = " ".join(credits.CREDITS)
    for required in (
        "Contains modified Copernicus Sentinel data",
        "Produced using Copernicus WorldDEM-30",
        "© ESA WorldCover project 2021",
        "Source: EC JRC/Google",
        "GEOGloWS ECMWF Streamflow Service",
        "FABDEM",
    ):
        assert required in text
    assert "CC BY-NC-SA 4.0" in credits.LICENCE
