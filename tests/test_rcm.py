"""Tests for the RCM (RADARSAT Constellation Mission) footprint-only geometry."""

import json
import math

import numpy as np
import pytest

from s1_geometry import (
    RCM_HEADING_UNCERTAINTY_DEG,
    RCMAngles,
    estimate_geometry,
    estimate_rcm_angles,
    load_rcm_profiles,
    rcm_expected_heading_deg,
    rcm_footprint,
)
from s1_geometry.cli import main
from s1_geometry.table import RCM_COLUMNS, add_rcm_angle_columns
from tests.rcm_rings import make_rcm_ring, offset_point, ring_to_wkb

# A real SC50MC descending product (RCM3, 2026-01-19, Arctic) from the EODMS catalogue.
REAL_RING = [
    (134.17983, 73.44878),
    (133.69852, 72.15727),
    (143.92842, 71.53679),
    (145.14027, 72.79865),
]


def _polygon_json(ring):
    pts = [list(map(float, p)) for p in ring]
    return json.dumps({"type": "Polygon", "coordinates": [[*pts, pts[0]]]})


# --- footprint --------------------------------------------------------------------------------


def test_expected_heading_is_north_going_when_ascending_and_south_going_when_descending():
    asc = rcm_expected_heading_deg(10.0, "Ascending")
    desc = rcm_expected_heading_deg(10.0, "Descending")
    assert math.cos(math.radians(asc)) > 0 > math.cos(math.radians(desc))
    # the inclination of 97.74 deg puts the equatorial track ~8 deg west of north
    assert asc == pytest.approx(360.0 - 7.74 / math.cos(math.radians(10.0)), abs=1.5)


@pytest.mark.parametrize("heading, orbit", [(351.8, "Ascending"), (188.2, "Descending")])
@pytest.mark.parametrize("order", ["ccw", "cw"])
@pytest.mark.parametrize("start", [0, 1, 2, 3])
def test_heading_does_not_depend_on_vertex_order(heading, orbit, order, start):
    ring = make_rcm_ring(10.0, 19.0, heading, order=order, start=start)
    fp = rcm_footprint(ring, orbit)
    assert fp.heading_deg == pytest.approx(heading, abs=0.05)
    assert fp.swath_km == pytest.approx(356.0, abs=1.0)


def test_near_range_line_is_on_the_right_of_the_flight():
    ring = make_rcm_ring(10.0, 19.0, 351.8)
    fp = rcm_footprint(ring, "Ascending")
    assert fp.near_mid @ fp.look < fp.far_mid @ fp.look
    # a point on the right of the flight (east of an ascending track) is the far side
    east = offset_point(10.0, 19.0, 100.0, 0.0)
    west = offset_point(10.0, 19.0, -100.0, 0.0)
    assert fp.dfrac(*east) > 0.5 > fp.dfrac(*west)


def test_dfrac_is_zero_near_one_far_and_half_at_the_centre():
    fp = rcm_footprint(make_rcm_ring(10.0, 19.0, 351.8), "Ascending")
    assert float(fp.dfrac(10.0, 19.0)) == pytest.approx(0.5, abs=1e-3)
    h = math.radians(351.8)
    right = (math.cos(h), -math.sin(h))  # unit vector to the right of the flight
    far = offset_point(10.0, 19.0, 178.0 * right[0], 178.0 * right[1])
    near = offset_point(10.0, 19.0, -178.0 * right[0], -178.0 * right[1])
    assert float(fp.dfrac(*far)) == pytest.approx(1.0, abs=0.01)
    assert float(fp.dfrac(*near)) == pytest.approx(0.0, abs=0.01)


def test_skewed_footprint_does_not_leak_into_dfrac():
    """dfrac is measured perpendicular to the flight, so shearing the far line changes nothing."""
    plain = rcm_footprint(make_rcm_ring(10.0, 19.0, 351.8), "Ascending")
    skewed = rcm_footprint(make_rcm_ring(10.0, 19.0, 351.8, skew_km=30.0), "Ascending")
    assert skewed.swath_km == pytest.approx(plain.swath_km, abs=0.5)
    assert skewed.heading_deg == pytest.approx(plain.heading_deg, abs=0.05)


def test_dateline_footprint_is_a_normal_footprint():
    ring = make_rcm_ring(179.8, 30.0, 350.0)
    assert ring[:, 0].min() < -170.0 < 170.0 < ring[:, 0].max()  # really straddles +-180
    fp = rcm_footprint(ring, "Ascending")
    assert fp.heading_deg == pytest.approx(350.0, abs=0.05)
    assert fp.swath_km == pytest.approx(356.0, abs=1.0)
    assert float(fp.dfrac(179.8, 30.0)) == pytest.approx(0.5, abs=1e-3)
    assert float(fp.dfrac(-180.2, 30.0)) == pytest.approx(0.5, abs=1e-3)  # same point, other side


def test_wkb_and_array_footprints_agree():
    ring = make_rcm_ring(10.0, 19.0, 351.8)
    from_wkb = rcm_footprint(ring_to_wkb(ring), "Ascending")
    from_array = rcm_footprint(ring, "Ascending")
    assert from_wkb.heading_deg == pytest.approx(from_array.heading_deg)
    assert from_wkb.swath_km == pytest.approx(from_array.swath_km)


def test_ring_with_the_wrong_number_of_corners_is_rejected():
    with pytest.raises(ValueError):
        rcm_footprint(make_rcm_ring(10.0, 19.0, 351.8)[:3], "Ascending")


def test_orbit_direction_is_required_to_be_known():
    with pytest.raises(ValueError):
        rcm_footprint(make_rcm_ring(10.0, 19.0, 351.8), "Sideways")


# --- heading at a point -----------------------------------------------------------------------


def test_heading_at_the_centre_is_the_product_heading():
    fp = rcm_footprint(make_rcm_ring(10.0, 50.0, 340.0), "Ascending")
    assert float(fp.heading_at(10.0, 50.0)) == pytest.approx(fp.heading_deg, abs=0.01)


@pytest.mark.parametrize("lat", [20.0, 50.0])
@pytest.mark.parametrize(
    "orbit, heading, sign",
    [("Ascending", 345.0, 1), ("Descending", 195.0, -1)],
)
def test_convergence_term_sign_and_size(lat, orbit, heading, sign):
    """Meridians converge toward the pole: dx tan(lat) / R to the right (asc) or left (desc)."""
    fp = rcm_footprint(make_rcm_ring(10.0, lat, heading), orbit)
    h = math.radians(fp.heading_deg)
    right = (math.cos(h), -math.sin(h))
    point = offset_point(10.0, lat, 150.0 * right[0], 150.0 * right[1])
    expected = sign * math.degrees(150.0 / 6371.0 * math.tan(math.radians(fp.frame.lat0)))
    delta = (float(fp.heading_at(*point)) - fp.heading_deg + 180.0) % 360.0 - 180.0
    assert delta == pytest.approx(expected, rel=0.03)


def test_heading_at_is_vectorised():
    fp = rcm_footprint(make_rcm_ring(10.0, 50.0, 340.0), "Ascending")
    lon = np.array([9.0, 10.0, 11.0])
    lat = np.array([50.0, 50.0, 50.0])
    out = fp.heading_at(lon, lat)
    assert out.shape == (3,)
    assert out[0] != out[2]


# --- estimate_rcm_angles ----------------------------------------------------------------------


def test_calibrated_beam_gives_all_three_angles():
    ring = make_rcm_ring(10.0, 19.0, 351.8)
    result = estimate_rcm_angles(ring, 10.0, 19.0, "Ascending", "SC50MA")
    assert isinstance(result, RCMAngles)
    assert result.calibrated and result.n_products > 0
    assert result.dfrac == pytest.approx(0.5, abs=1e-3)
    assert 15.0 < result.incidence_deg < 55.0
    assert 10.0 < result.elevation_deg < 50.0
    assert result.elevation_deg < result.incidence_deg  # earth curvature
    assert result.heading_deg == pytest.approx(351.8, abs=0.05)
    assert result.heading_validated
    assert result.heading_uncertainty_deg == RCM_HEADING_UNCERTAINTY_DEG
    assert result.incidence_uncertainty_deg > 0


def test_incidence_grows_from_near_to_far_range():
    ring = make_rcm_ring(10.0, 19.0, 351.8)
    h = math.radians(351.8)
    right = (math.cos(h), -math.sin(h))
    angles = [
        estimate_rcm_angles(
            ring,
            *offset_point(10.0, 19.0, km * right[0], km * right[1]),
            "Ascending",
            "SC50MA",
        ).incidence_deg
        for km in (-150.0, 0.0, 150.0)
    ]
    assert angles[0] < angles[1] < angles[2]


def test_beam_without_a_profile_keeps_the_heading_and_returns_nan_angles():
    ring = make_rcm_ring(10.0, 19.0, 351.8)
    result = estimate_rcm_angles(ring, 10.0, 19.0, "Ascending", "NOT_A_BEAM")
    assert not result.calibrated and result.n_products == 0
    assert math.isnan(result.incidence_deg) and math.isnan(result.elevation_deg)
    assert result.heading_deg == pytest.approx(351.8, abs=0.05)


def test_reference_point_outside_the_swath_raises_or_gives_nan():
    ring = make_rcm_ring(10.0, 19.0, 351.8)
    with pytest.raises(ValueError, match="outside"):
        estimate_rcm_angles(ring, 20.0, 19.0, "Ascending", "SC50MA")
    result = estimate_rcm_angles(ring, 20.0, 19.0, "Ascending", "SC50MA", on_outside="nan")
    assert math.isnan(result.heading_deg) and math.isnan(result.incidence_deg)
    assert math.isnan(result.dfrac)
    assert result.heading_product_deg == pytest.approx(351.8, abs=0.05)


def test_unknown_on_outside_is_rejected():
    ring = make_rcm_ring(10.0, 19.0, 351.8)
    with pytest.raises(ValueError, match="on_outside"):
        estimate_rcm_angles(ring, 10.0, 19.0, "Ascending", "SC50MA", on_outside="ignore")


def test_polar_footprint_is_flagged_not_validated():
    result = estimate_rcm_angles(REAL_RING, 139.24, 72.49, "Descending", "SC50MC")
    assert not result.heading_validated
    assert math.isnan(result.heading_uncertainty_deg)
    assert result.extrapolated  # the SC50MC truth stops near 57 deg
    assert result.incidence_deg == pytest.approx(46.06, abs=0.02)
    assert result.elevation_deg == pytest.approx(41.21, abs=0.02)


def test_custom_profiles_are_honoured():
    ring = make_rcm_ring(10.0, 19.0, 351.8)
    profiles = {
        "TOY": {
            "incidence": [0.0, 0.0, 10.0, 20.0],
            "elevation": [0.0, 0.0, 5.0, 10.0],
            "rmse_incidence": 0.1,
            "rmse_elevation": 0.1,
            "n_products": 3,
            "lat_range": [10.0, 30.0],
        }
    }
    result = estimate_rcm_angles(ring, 10.0, 19.0, "Ascending", "TOY", profiles=profiles)
    assert result.incidence_deg == pytest.approx(25.0, abs=0.05)  # 10*0.5 + 20
    assert result.elevation_deg == pytest.approx(12.5, abs=0.05)
    assert not result.extrapolated
    assert math.isnan(result.incidence_uncertainty_deg)  # no leave-one-out figure supplied


def test_shipped_profiles_cover_the_scansar_beams():
    profiles = load_rcm_profiles()
    for beam in ("SC50MA", "SC50MB", "SC50MC", "SC50MD", "SC50ME"):
        assert beam in profiles
        assert len(profiles[beam]["incidence"]) == 4  # cubic


# --- estimate_geometry ------------------------------------------------------------------------


def test_estimate_geometry_rcm_defaults_to_the_footprint_centre():
    ring = make_rcm_ring(10.0, 19.0, 351.8)
    geo = estimate_geometry(ring, mode="RCM", beam="SC50MA", orbit_direction="Ascending")
    assert geo.mode == "RCM"
    assert geo.heading_deg == pytest.approx(351.8, abs=0.05)
    assert geo.incidence_deg is not None and geo.elevation_deg is not None
    assert geo.calibrated is True and geo.extrapolated is False


def test_estimate_geometry_rcm_accepts_wkb():
    ring = make_rcm_ring(10.0, 19.0, 351.8)
    geo = estimate_geometry(
        ring_to_wkb(ring), mode="RCM", beam="SC50MA", orbit_direction="Ascending"
    )
    assert geo.heading_deg == pytest.approx(351.8, abs=0.05)


def test_estimate_geometry_rcm_uncalibrated_beam_has_no_angles():
    ring = make_rcm_ring(10.0, 19.0, 351.8)
    geo = estimate_geometry(ring, mode="RCM", beam="NOT_A_BEAM", orbit_direction="Ascending")
    assert geo.incidence_deg is None and geo.elevation_deg is None
    assert geo.calibrated is False
    assert geo.heading_deg == pytest.approx(351.8, abs=0.05)


@pytest.mark.parametrize("kwargs", [{"beam": "SC50MA"}, {"orbit_direction": "Ascending"}])
def test_estimate_geometry_rcm_needs_beam_and_orbit(kwargs):
    with pytest.raises(ValueError):
        estimate_geometry(make_rcm_ring(10.0, 19.0, 351.8), mode="RCM", **kwargs)


def test_estimate_geometry_rcm_needs_lon_and_lat_together():
    with pytest.raises(ValueError):
        estimate_geometry(
            make_rcm_ring(10.0, 19.0, 351.8),
            ref_lon=10.0,
            mode="RCM",
            beam="SC50MA",
            orbit_direction="Ascending",
        )


def test_left_look_mirrors_the_rcm_footprint():
    """The new ``look`` option flips near and far; right is the default and unchanged."""
    ring = make_rcm_ring(10.0, 19.0, 351.8)
    right, left = rcm_footprint(ring, "Ascending"), rcm_footprint(ring, "Ascending", look="Left")
    assert right.look_sign == 1.0 and left.look_sign == -1.0
    assert right.heading_deg == pytest.approx(left.heading_deg, abs=1e-6)
    h = math.radians(351.8)
    point = offset_point(10.0, 19.0, 100 * math.cos(h), -100 * math.sin(h))  # right of the track
    assert right.dfrac(*point) + left.dfrac(*point) == pytest.approx(1.0, abs=1e-6)
    with pytest.raises(ValueError):
        rcm_footprint(ring, "Ascending", look="Up")


def test_expected_heading_depends_on_the_orbit_inclination():
    rcm = rcm_expected_heading_deg(30.0, "Ascending")
    other = rcm_expected_heading_deg(30.0, "Ascending", inclination_deg=98.6)
    assert rcm != other
    assert other == pytest.approx(rcm_expected_heading_deg(30.0, "Ascending", 98.6))


# --- table ------------------------------------------------------------------------------------


def _frame(n=3):
    pd = pytest.importorskip("pandas")
    rings = [make_rcm_ring(10.0 + 5 * i, 19.0 + 3 * i, 351.8) for i in range(n)]
    return pd.DataFrame(
        {
            "geometry": [ring_to_wkb(r) for r in rings],
            "orbitDirection": ["Ascending"] * n,
            "beamMnemonic": ["SC50MA", "SC50MA", "NOT_A_BEAM"][:n],
        }
    )


def test_add_rcm_angle_columns_adds_the_documented_columns():
    df = _frame()
    out = add_rcm_angle_columns(df)
    assert set(RCM_COLUMNS) <= set(out.columns)
    assert not set(RCM_COLUMNS) & set(df.columns)  # the input is not modified
    assert out["rcm_angles_calibrated"].tolist() == [True, True, False]
    assert out["sar_incidence_angle"].iloc[:2].notna().all()
    assert np.isnan(out["sar_incidence_angle"].iloc[2])
    assert out["sar_ground_heading"].notna().all()
    assert out["rcm_dfrac"].iloc[0] == pytest.approx(0.5, abs=1e-3)


def test_add_rcm_angle_columns_bad_row_is_nan_not_an_error():
    df = _frame()
    df.loc[1, "geometry"] = b""
    out = add_rcm_angle_columns(df)
    assert np.isnan(out["sar_ground_heading"].iloc[1])
    assert out["sar_ground_heading"].iloc[0] == pytest.approx(351.8, abs=0.05)
    with pytest.raises(ValueError):
        add_rcm_angle_columns(df, on_error="raise")


def test_add_rcm_angle_columns_reference_point_columns():
    df = _frame(2)
    h = math.radians(351.8)
    right = (math.cos(h), -math.sin(h))
    pts = [
        offset_point(10.0 + 5 * i, 19.0 + 3 * i, 100 * right[0], 100 * right[1]) for i in range(2)
    ]
    df["lon"], df["lat"] = [p[0] for p in pts], [p[1] for p in pts]
    centre = add_rcm_angle_columns(df)
    shifted = add_rcm_angle_columns(df, lon="lon", lat="lat")
    assert (shifted["sar_incidence_angle"] > centre["sar_incidence_angle"]).all()


# --- CLI --------------------------------------------------------------------------------------


def test_cli_rcm_json(capsys):
    polygon = _polygon_json(make_rcm_ring(10.0, 19.0, 351.8))
    assert main(["rcm", polygon, "--orbit", "Ascending", "--beam", "SC50MA", "--json"]) == 0
    result = json.loads(capsys.readouterr().out)
    assert result["calibrated"] is True
    assert result["heading_deg"] == pytest.approx(351.8, abs=0.05)
    assert result["incidence_deg"] > result["elevation_deg"] > 0


def test_cli_rcm_text_and_nan_as_null(capsys):
    polygon = _polygon_json(REAL_RING)
    assert main(["rcm", polygon, "--orbit", "Descending", "--beam", "SC50MC"]) == 0
    out = capsys.readouterr().out
    assert "incidence_deg: 46.0" in out
    assert "heading_validated: False" in out
    assert main(["rcm", polygon, "--orbit", "Descending", "--beam", "SC50MC", "--json"]) == 0
    assert json.loads(capsys.readouterr().out)["heading_uncertainty_deg"] is None


def test_cli_rcm_reference_point_outside_is_a_usage_error(capsys):
    polygon = _polygon_json(make_rcm_ring(10.0, 19.0, 351.8))
    with pytest.raises(SystemExit) as exc:
        main(
            [
                "rcm",
                polygon,
                "--orbit",
                "Ascending",
                "--beam",
                "SC50MA",
                "--lon",
                "40",
                "--lat",
                "19",
            ]
        )
    assert exc.value.code == 2
    assert "outside" in capsys.readouterr().err


def test_cli_rcm_needs_lon_and_lat_together():
    polygon = _polygon_json(make_rcm_ring(10.0, 19.0, 351.8))
    with pytest.raises(SystemExit) as exc:
        main(["rcm", polygon, "--orbit", "Ascending", "--beam", "SC50MA", "--lon", "10"])
    assert exc.value.code == 2
