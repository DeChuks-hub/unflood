"""Parsers and image helpers for the downloaded data, tested on small synthetic inputs."""

import numpy as np
import pytest

from ambaliya.data import geoglows, sentinel1


def test_geoglows_csv_is_read_as_dates_and_discharge(tmp_path):
    p = tmp_path / "reach.csv"
    p.write_text(
        "time,140651997\n2022-10-06 00:00:00+00:00,21050.5\n2022-10-07 00:00:00+00:00,21116.9\n",
        encoding="utf-8",
    )
    d, q = geoglows.read_csv(p)
    assert list(d) == [np.datetime64("2022-10-06"), np.datetime64("2022-10-07")]
    np.testing.assert_allclose(q, [21050.5, 21116.9])


CALIBRATION_XML = """<?xml version="1.0"?><calibration><calibrationVectorList count="2">
<calibrationVector><line>0</line><pixel count="3">0 100 200</pixel>
<sigmaNought count="3">500 600 700</sigmaNought></calibrationVector>
<calibrationVector><line>100</line><pixel count="3">0 100 200</pixel>
<sigmaNought count="3">520 620 720</sigmaNought></calibrationVector>
</calibrationVectorList></calibration>"""

GEOLOCATION_XML = """<?xml version="1.0"?><product><geolocationGrid><geolocationGridPointList count="2">
<geolocationGridPoint><line>0</line><pixel>0</pixel><latitude>7.1</latitude><longitude>6.2</longitude>
<height>150</height><incidenceAngle>30.9</incidenceAngle></geolocationGridPoint>
<geolocationGridPoint><line>0</line><pixel>1263</pixel><latitude>7.12</latitude><longitude>6.31</longitude>
<height>130</height><incidenceAngle>31.5</incidenceAngle></geolocationGridPoint>
</geolocationGridPointList></geolocationGrid></product>"""


def test_calibration_table_is_parsed_and_interpolated():
    lines, pixels, table = sentinel1.parse_calibration(CALIBRATION_XML)
    assert table.shape == (2, 3) and table[1, 2] == 720
    assert list(lines) == [0, 100] and list(pixels) == [0, 100, 200]
    # A constant DN of 600 at the centre of the table: A = 610 there, sigma0 = 600^2 / 610^2.
    dn = np.full((1, 1), 600)
    sigma0 = sentinel1.calibrate(dn, CALIBRATION_XML, np.array([50.0]), np.array([100.0]))
    assert sigma0[0, 0] == pytest.approx(600**2 / 610**2)
    assert np.isnan(
        sentinel1.calibrate(
            np.zeros((1, 1), int), CALIBRATION_XML, np.array([50.0]), np.array([100.0])
        )[0, 0]
    )


def test_geolocation_grid_is_parsed():
    g = sentinel1.parse_geolocation(GEOLOCATION_XML)
    np.testing.assert_allclose(g.pixel, [0, 1263])
    np.testing.assert_allclose(g.incidence, [30.9, 31.5])
    np.testing.assert_allclose(g.height, [150, 130])


def test_multilook_averages_intensity_and_coordinates():
    img = np.arange(16.0).reshape(4, 4)
    out, li, pi = sentinel1.multilook(img, 2, np.arange(4.0), np.arange(4.0) * 2)
    np.testing.assert_allclose(out, [[2.5, 4.5], [10.5, 12.5]])
    np.testing.assert_allclose(li, [0.5, 2.5])
    np.testing.assert_allclose(pi, [1.0, 5.0])
