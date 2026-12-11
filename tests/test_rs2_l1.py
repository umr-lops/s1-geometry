"""Tests for the RS2 L1 annotation reader of the calibration scripts (scripts/rs2_l1.py)."""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

from rs2_l1 import geometric_angles, read_annotation, to_ecef  # noqa: E402

PRODUCT = Path(
    "/legacy/project/cersat/public/cache/project/sarwing/data/RS2/L1/HV/2025/228/"
    "RS2_OK167504_PK1521150_DK1489222_SCWA_20250816_095754_HV_SGF"
)
needs_archive = pytest.mark.skipif(not PRODUCT.exists(), reason="RS2 L1 archive not mounted")


def test_to_ecef_known_points():
    assert to_ecef(0.0, 0.0) == pytest.approx([6378137.0, 0.0, 0.0])
    assert to_ecef(90.0, 0.0) == pytest.approx([0.0, 6378137.0, 0.0], abs=1e-6)
    assert to_ecef(0.0, 90.0)[2] == pytest.approx(6356752.314, abs=1e-2)


def test_nadir_point_has_zero_angles():
    sat = to_ecef(20.0, 10.0, 800e3)
    out = geometric_angles(sat, 20.0, 10.0)
    assert out["incidence"] == pytest.approx(0.0, abs=1e-6)
    assert out["elevation_geodetic"] == pytest.approx(0.0, abs=1e-6)
    assert out["slant_range"] == pytest.approx(800e3, abs=1e-3)
    assert out["sat_height"] == pytest.approx(800e3, abs=1e-3)


def test_incidence_exceeds_elevation_off_nadir():
    sat = to_ecef(0.0, 0.0, 800e3)
    out = geometric_angles(sat, 3.0, 0.0)
    assert out["incidence"] > out["elevation_geodetic"] > 0.0


@needs_archive
def test_read_real_product():
    ann = read_annotation(PRODUCT / "product.xml")
    assert ann.beam == "SCWA"
    assert ann.antenna_pointing in ("Right", "Left")
    assert ann.pass_direction in ("Ascending", "Descending")
    assert ann.n_lines > 1000 and ann.n_pixels > 1000
    assert ann.tie_lon.shape == (len(ann.tie_lines), len(ann.tie_pixels))
    assert ann.last_line_time > ann.first_line_time or ann.line_time_ordering == "Decreasing"


@needs_archive
def test_geometric_incidence_matches_the_annotated_edges():
    """The reader's own geometry reproduces the XML near/far incidence (0.016 deg max on 540)."""
    ann = read_annotation(PRODUCT / "product.xml")
    line = ann.n_lines // 2
    sat, _ = ann.satellite_state(ann.line_time(line))
    got = []
    for pixel in (0, ann.n_pixels - 1):
        lon, lat = ann.geolocate(line, pixel)
        got.append(float(geometric_angles(sat, lon, lat)["incidence"]))
    # which edge is pixel 0 depends on the pass and the look side, so compare the sorted pair
    assert sorted(got) == pytest.approx([ann.incidence_near_deg, ann.incidence_far_deg], abs=0.05)


@needs_archive
def test_satellite_height_matches_the_annotation():
    ann = read_annotation(PRODUCT / "product.xml")
    sat, _ = ann.satellite_state(ann.line_time(ann.n_lines // 2))
    lon, lat = ann.geolocate(ann.n_lines // 2, ann.n_pixels // 2)
    height = float(geometric_angles(sat, lon, lat)["sat_height"])
    assert height == pytest.approx(ann.satellite_height_m, abs=500.0)


@needs_archive
def test_zero_doppler_time_agrees_with_the_line_time():
    ann = read_annotation(PRODUCT / "product.xml")
    line = ann.n_lines // 2
    lon, lat = ann.geolocate(line, ann.n_pixels // 2)
    t = ann.zero_doppler_time(to_ecef(lon, lat))
    delta = abs((np.datetime64(t, "ns") - ann.line_time(line)).astype(float)) * 1e-9
    assert delta < 0.5
