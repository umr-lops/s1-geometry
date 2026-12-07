"""Tests for the RCM L1 annotation reader of the calibration scripts (scripts/rcm_l1.py)."""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

from rcm_l1 import L1Annotation, geometric_angles, read_annotation, to_ecef  # noqa: E402

ARCHIVE = Path("/legacy/project/cersat/public/provider/csa/satellite/l1/rcm")
DECREASING = (
    ARCHIVE / "rcm-2/sc50mc/2024/248/RCM2_OK3239783_PK3242483_1_SC50MC_20240904_102118_HH_HV_GRD"
)
INCREASING = (
    ARCHIVE / "rcm-2/sc50ma/2024/249/RCM2_OK3245026_PK3245028_1_SC50MA_20240905_222630_HH_HV_GRD"
)


def annotation(ordering: str) -> L1Annotation:
    lines, pixels = np.array([0.0, 100.0]), np.array([0.0, 100.0])
    grid = np.zeros((2, 2))
    t0 = np.datetime64("2024-01-01T00:00:00", "ns")
    return L1Annotation(
        name="x",
        satellite="RCM-2",
        beam="SC50MA",
        pass_direction="Ascending",
        antenna_pointing="Right",
        first_line_time=t0 + np.timedelta64(50, "s"),
        line_spacing_s=0.5,
        line_time_ordering=ordering,
        tie_lines=lines,
        tie_pixels=pixels,
        tie_lon=grid,
        tie_lat=grid,
        sv_time=np.array([t0]),
        sv_pos=np.zeros((1, 3)),
        inc_pixels=np.array([0.0, 100.0]),
        inc_angles=np.array([20.0, 40.0]),
        satellite_height_m=592e3,
    )


def test_line_time_follows_the_ordering():
    """Regression: an image whose time decreases with line index must not run time forwards."""
    up, down = annotation("Increasing"), annotation("Decreasing")
    first = up.first_line_time
    assert up.line_time(10.0) == first + np.timedelta64(5, "s")
    assert down.line_time(10.0) == first - np.timedelta64(5, "s")
    assert down.line_time(0.0) == first


def test_incidence_table_interpolates():
    assert annotation("Increasing").incidence_table(50.0) == pytest.approx(30.0)


def test_nadir_point_has_zero_angles():
    sat = to_ecef(10.0, 20.0, 592e3)
    geo = geometric_angles(sat, 10.0, 20.0)
    assert geo["incidence"] == pytest.approx(0.0, abs=1e-3)
    assert geo["elevation_geodetic"] == pytest.approx(0.0, abs=1e-3)


def test_elevation_is_smaller_than_incidence_off_nadir():
    sat = to_ecef(10.0, 20.0, 592e3)
    geo = geometric_angles(sat, 14.0, 20.0)
    assert 0.0 < geo["elevation_geodetic"] < geo["incidence"]


@pytest.mark.skipif(not DECREASING.exists(), reason="RCM L1 archive not mounted")
@pytest.mark.parametrize("product", [DECREASING, INCREASING])
def test_geometric_incidence_matches_the_product_table(product):
    """Real products: the satellite position from the state vectors reproduces the product's own
    incidence table (0.008 / 0.020 deg RMSE measured), including the Decreasing-time product."""
    ann = read_annotation(product / "metadata" / "product.xml")
    line = np.linspace(0, ann.n_lines - 1, 7)[:, None] * np.ones((1, 15))
    pixel = np.ones((7, 1)) * np.linspace(0, ann.n_pixels - 1, 15)[None, :]
    lon, lat = ann.geolocate(line, pixel)
    geo = geometric_angles(ann.satellite_ecef(ann.line_time(line)), lon, lat)
    diff = geo["incidence"] - ann.incidence_table(pixel)
    assert np.sqrt(np.mean(diff**2)) < 0.05
