"""Sentinel-1 GRD radar backscatter for the Lokoja window: download, calibrate and geocode.

Source: Microsoft Planetary Computer, collection ``sentinel-1-grd`` (Copernicus Sentinel data,
free and open; no account needed). We read only the part of each scene that covers the model
domain, using HTTP range requests on the cloud-optimised GeoTIFF.

Processing, step by step (each is a plain function below):

1. ``download_window``: find the image rows/columns of the domain from the product's
   geolocation grid and save that window of the VV band (digital numbers, DN), together with
   the product annotation, calibration and noise files, under raw/s1/<scene>/. By default we
   read the file's first overview: 2 x 2 averages (20 m pixels), a quarter of the data and
   less speckle than the 10 m image.
2. ``calibrate``: sigma0 = DN^2 / A^2, with A the sigmaNought calibration table interpolated
   to each pixel (ESA, "Radiometric Calibration of S-1 Level-1 Products"). Thermal noise is
   not subtracted; open water stays far below land either way (see docs/METHOD.md).
3. ``multilook``: average intensity over blocks of pixels to reduce speckle further.
4. ``geocode``: place each model-grid cell in the image. GRD images are projected onto a
   reference height that the geolocation grid only knows at points ~12-19 km apart. A cell
   whose true height h differs from that interpolated reference h_ref appears shifted towards
   the radar by (h - h_ref) / tan(theta) in ground range (theta = incidence angle). We correct
   this with the DEM; it matters next to hills such as Mount Patti above Lokoja.
"""

from __future__ import annotations

import json
import urllib.request
import xml.etree.ElementTree as ET
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from ambaliya.data.download import USER_AGENT
from ambaliya.paths import raw_dir

STAC = "https://planetarycomputer.microsoft.com/api/stac/v1"
TOKEN = "https://planetarycomputer.microsoft.com/api/sas/v1/token/sentinel-1-grd"
GROUND_PIXEL = 10.0  # GRDH pixel spacing (m) in range and azimuth


def _get(url: str) -> bytes:
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(req, timeout=120) as resp:
        return resp.read()


def _token() -> str:
    return json.loads(_get(TOKEN))["token"]


def search(day: str, lon: float, lat: float) -> dict:
    """The GRD item covering (lon, lat) acquired on ``day`` (YYYY-MM-DD)."""
    body = json.dumps(
        {
            "collections": ["sentinel-1-grd"],
            "intersects": {"type": "Point", "coordinates": [lon, lat]},
            "datetime": f"{day}T00:00:00Z/{day}T23:59:59Z",
            "limit": 10,
        }
    ).encode()
    req = urllib.request.Request(
        f"{STAC}/search",
        data=body,
        method="POST",
        headers={"Content-Type": "application/json", "User-Agent": USER_AGENT},
    )
    with urllib.request.urlopen(req, timeout=120) as resp:
        feats = json.loads(resp.read())["features"]
    if len(feats) != 1:
        raise RuntimeError(f"expected one scene on {day}, found {len(feats)}")
    return feats[0]


# ------------------------------------------------------------------------- annotations
@dataclass
class GeoGrid:
    """The product's geolocation grid: image (line, pixel) <-> (lon, lat, height, incidence)."""

    line: np.ndarray
    pixel: np.ndarray
    lon: np.ndarray
    lat: np.ndarray
    height: np.ndarray
    incidence: np.ndarray  # degrees


def parse_geolocation(annotation_xml: str) -> GeoGrid:
    root = ET.fromstring(annotation_xml)
    pts = root.findall(".//geolocationGridPoint")
    cols = {
        k: np.array([float(p.find(k).text) for p in pts])
        for k in ("line", "pixel", "longitude", "latitude", "height", "incidenceAngle")
    }
    return GeoGrid(
        cols["line"],
        cols["pixel"],
        cols["longitude"],
        cols["latitude"],
        cols["height"],
        cols["incidenceAngle"],
    )


def parse_calibration(calibration_xml: str):
    """Return (lines, pixels, sigmaNought table) of the calibration vectors."""
    root = ET.fromstring(calibration_xml)
    vecs = root.findall(".//calibrationVector")
    lines = np.array([int(v.find("line").text) for v in vecs])
    pixels = np.array([int(x) for x in vecs[0].find("pixel").text.split()])
    table = np.array([[float(x) for x in v.find("sigmaNought").text.split()] for v in vecs])
    for v in vecs:  # all vectors must share the same pixel positions for the 2D interpolation
        if not np.array_equal([int(x) for x in v.find("pixel").text.split()], pixels):
            raise ValueError("calibration vectors use different pixel positions")
    return lines, pixels, table


# ---------------------------------------------------------------------------- download
def scene_dir(item_id: str) -> Path:
    return raw_dir() / "s1" / item_id


def download_window(
    item: dict, lonlat_box, overview_level: int | None = 0, margin_px: int = 400
) -> Path:
    """Save the VV window covering ``lonlat_box`` (W, S, E, N) and the scene's XML files.

    ``overview_level=0`` reads the file's first overview (2 x 2 averages, 20 m pixels);
    ``None`` reads full resolution. The window is stored compressed with its position in the
    full image.
    """
    import rasterio
    from rasterio.windows import Window
    from scipy.interpolate import LinearNDInterpolator

    out = scene_dir(item["id"])
    if (out / "window.json").exists():
        return out
    out.mkdir(parents=True, exist_ok=True)
    token = _token()
    (out / "item.json").write_text(json.dumps(item, indent=1), encoding="utf-8")

    # Planetary Computer renames the SAFE files: the main product annotation (with the
    # geolocation grid) is annotation/iw-vv.xml, while the STAC "schema-product" asset points
    # at the RFI annotation instead.
    manifest_url = item["assets"]["safe-manifest"]["href"]
    manifest = _get(f"{manifest_url}?{token}").decode()
    (out / "manifest.safe").write_text(manifest, encoding="utf-8")
    base = manifest_url.rsplit("/", 1)[0]
    files = {
        "annotation-vv.xml": f"{base}/annotation/iw-vv.xml",
        "calibration-vv.xml": item["assets"]["schema-calibration-vv"]["href"],
        "noise-vv.xml": item["assets"]["schema-noise-vv"]["href"],
    }
    for name, url in files.items():
        (out / name).write_bytes(_get(f"{url}?{token}"))

    geo = parse_geolocation((out / "annotation-vv.xml").read_text(encoding="utf-8"))
    to_img = LinearNDInterpolator(np.c_[geo.lon, geo.lat], np.c_[geo.line, geo.pixel])
    w, s, e, n = lonlat_box
    edge = np.linspace(0, 1, 11)
    lons = np.r_[w + (e - w) * edge, np.full(11, e), e - (e - w) * edge, np.full(11, w)]
    lats = np.r_[np.full(11, s), s + (n - s) * edge, np.full(11, n), n - (n - s) * edge]
    rc = to_img(lons, lats)
    if np.isnan(rc).any():
        raise RuntimeError("the domain is not fully inside this scene")

    href = f"{item['assets']['vv']['href']}?{token}"
    with rasterio.open(href) as full:
        full_h, full_w = full.height, full.width
    opts = {} if overview_level is None else {"overview_level": overview_level}
    with rasterio.open(href, **opts) as src:
        sr, sc = full_h / src.height, full_w / src.width  # full-res pixels per window pixel
        r0 = max(int((rc[:, 0].min() - margin_px) / sr), 0)
        r1 = min(int((rc[:, 0].max() + margin_px) / sr) + 1, src.height)
        c0 = max(int((rc[:, 1].min() - margin_px) / sc), 0)
        c1 = min(int((rc[:, 1].max() + margin_px) / sc) + 1, src.width)
        dn = src.read(1, window=Window(c0, r0, c1 - c0, r1 - r0))
    np.savez_compressed(out / "vv_window.npz", dn=dn)
    meta = {
        "overview_level": overview_level,
        "row_off": r0,
        "col_off": c0,
        "height": int(dn.shape[0]),
        "width": int(dn.shape[1]),
        "scale_row": sr,
        "scale_col": sc,
        "full_height": full_h,
        "full_width": full_w,
        "bytes_uncompressed": int(dn.nbytes),
        "lonlat_box": list(lonlat_box),
    }
    (out / "window.json").write_text(json.dumps(meta, indent=1), encoding="utf-8")
    return out


def load_window(item_id: str):
    """Return (dn, lines, pixels, meta): the window and the full-resolution image coordinates
    (line, pixel) of the centre of each of its rows and columns."""
    out = scene_dir(item_id)
    meta = json.loads((out / "window.json").read_text(encoding="utf-8"))
    dn = np.load(out / "vv_window.npz")["dn"]
    lines = (meta["row_off"] + np.arange(meta["height"]) + 0.5) * meta["scale_row"] - 0.5
    pixels = (meta["col_off"] + np.arange(meta["width"]) + 0.5) * meta["scale_col"] - 0.5
    return dn, lines, pixels, meta


# -------------------------------------------------------------------------- processing
def calibrate(
    dn: np.ndarray, calibration_xml: str, lines: np.ndarray, pixels: np.ndarray
) -> np.ndarray:
    """Radar backscatter sigma0 (linear) = DN^2 / A^2, for a window whose rows and columns sit
    at full-resolution image coordinates ``lines`` and ``pixels``."""
    from scipy.interpolate import RegularGridInterpolator

    cal_lines, cal_pixels, table = parse_calibration(calibration_xml)
    interp = RegularGridInterpolator(
        (cal_lines, cal_pixels), table, bounds_error=False, fill_value=None
    )
    # The table is smooth: evaluate every 25th row, then interpolate linearly along rows.
    coarse = lines[::25] if lines.size > 25 else lines
    if coarse[-1] != lines[-1]:
        coarse = np.r_[coarse, lines[-1]]
    a_coarse = interp(np.stack(np.meshgrid(coarse, pixels, indexing="ij"), axis=-1))
    a = np.empty(dn.shape)
    for j in range(dn.shape[1]):
        a[:, j] = np.interp(lines, coarse, a_coarse[:, j])
    with np.errstate(divide="ignore", invalid="ignore"):
        sigma0 = dn.astype(float) ** 2 / a**2
    sigma0[dn == 0] = np.nan  # no data outside the swath
    return sigma0


def multilook(intensity: np.ndarray, looks: int, lines: np.ndarray, pixels: np.ndarray):
    """Average intensity over looks x looks blocks (speckle reduction, coarser pixels).

    Returns the averaged image and the image coordinates of its rows and columns.
    """
    if looks == 1:
        return intensity, lines, pixels
    ny, nx = (s - s % looks for s in intensity.shape)
    blocks = intensity[:ny, :nx].reshape(ny // looks, looks, nx // looks, looks)
    with np.errstate(invalid="ignore"):
        image = np.nanmean(blocks, axis=(1, 3))
    return (
        image,
        lines[:ny].reshape(-1, looks).mean(axis=1),
        pixels[:nx].reshape(-1, looks).mean(axis=1),
    )


def geocode(
    image: np.ndarray,
    lines: np.ndarray,
    pixels: np.ndarray,
    geo: GeoGrid,
    grid,
    dem: np.ndarray,
    terrain_correction: bool = True,
) -> np.ndarray:
    """Sample an image onto ``grid`` (a geo.Grid), correcting terrain displacement.

    ``lines``/``pixels`` give the full-resolution image coordinates of the image's rows and
    columns; ``dem`` holds the ground height (m) of each grid cell.
    """
    from rasterio.warp import transform as warp_transform
    from scipy.interpolate import LinearNDInterpolator
    from scipy.ndimage import map_coordinates

    gx, gy = warp_transform("EPSG:4326", grid.crs, geo.lon.tolist(), geo.lat.tolist())
    gxy = np.c_[gx, gy]
    x, y = grid.centres()
    xx, yy = np.meshgrid(x, y)
    line = LinearNDInterpolator(gxy, geo.line)(xx, yy)
    pixel = LinearNDInterpolator(gxy, geo.pixel)(xx, yy)
    if terrain_correction:
        h_ref = LinearNDInterpolator(gxy, geo.height)(xx, yy)
        theta = LinearNDInterpolator(gxy, np.radians(geo.incidence))(xx, yy)
        pixel = pixel - (dem - h_ref) / np.tan(theta) / GROUND_PIXEL  # towards near range
    # Full-resolution coordinates -> fractional row/column indices of this image.
    r = np.interp(line, lines, np.arange(lines.size), left=np.nan, right=np.nan)
    c = np.interp(pixel, pixels, np.arange(pixels.size), left=np.nan, right=np.nan)
    bad = np.isnan(r) | np.isnan(c)
    out = map_coordinates(
        image,
        [np.where(bad, 0, r).ravel(), np.where(bad, 0, c).ravel()],
        order=1,
        mode="constant",
        cval=np.nan,
    ).reshape(grid.shape)
    out[bad] = np.nan
    return out
