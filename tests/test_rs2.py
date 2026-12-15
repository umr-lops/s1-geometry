"""Tests for the RS2 (RADARSAT-2) footprint-only geometry."""

import json
import math

import numpy as np
import pytest

from s1_geometry import (
    RS2_HEADING_UNCERTAINTY_DEG,
    RS2Angles,
    estimate_geometry,
    estimate_rs2_angles,
    load_rs2_beams,
    rs2_footprint,
    rs2_satellite_height_m,
)
from s1_geometry.cli import main
from s1_geometry.table import RS2_COLUMNS, add_rs2_angle_columns
from tests.rcm_rings import make_rcm_ring, offset_point, ring_to_wkb

SWATH, LENGTH = 450.0, 520.0  # a ScanSAR Wide segment
ASC_HEADING, DESC_HEADING = 351.8, 188.2


def ring(lon0=10.0, lat0=19.0, heading=ASC_HEADING, **kwargs):
    kwargs.setdefault("swath_km", SWATH)
    kwargs.setdefault("length_km", LENGTH)
    return make_rcm_ring(lon0, lat0, heading, **kwargs)


def _polygon_json(r):
    pts = [list(map(float, p)) for p in r]
    return json.dumps({"type": "Polygon", "coordinates": [[*pts, pts[0]]]})


# --- footprint --------------------------------------------------------------------------------


@pytest.mark.parametrize("order", ["ccw", "cw"])
@pytest.mark.parametrize("start", [0, 1, 3])
def test_heading_does_not_depend_on_vertex_order(order, start):
    fp = rs2_footprint(ring(order=order, start=start), "Ascending")
    assert fp.heading_deg == pytest.approx(ASC_HEADING, abs=0.1)


def test_descending_heading_is_southward():
    fp = rs2_footprint(ring(heading=DESC_HEADING), "Descending")
    assert fp.heading_deg == pytest.approx(DESC_HEADING, abs=0.1)
    assert not fp.ascending


def test_dfrac_is_zero_near_one_far_and_half_at_the_centre():
    r = ring()
    fp = rs2_footprint(r, "Ascending")
    h = math.radians(ASC_HEADING)
    right = (math.cos(h), -math.sin(h))
    near = offset_point(10.0, 19.0, -SWATH / 2 * right[0] * 0.98, -SWATH / 2 * right[1] * 0.98)
    far = offset_point(10.0, 19.0, SWATH / 2 * right[0] * 0.98, SWATH / 2 * right[1] * 0.98)
    assert fp.dfrac(10.0, 19.0) == pytest.approx(0.5, abs=0.01)
    assert fp.dfrac(*near) == pytest.approx(0.01, abs=0.02)
    assert fp.dfrac(*far) == pytest.approx(0.99, abs=0.02)


def test_left_looking_flips_near_and_far():
    r = ring()
    right, left = rs2_footprint(r, "Ascending", "Right"), rs2_footprint(r, "Ascending", "Left")
    h = math.radians(ASC_HEADING)
    point = offset_point(10.0, 19.0, 100 * math.cos(h), -100 * math.sin(h))  # right of the track
    assert right.dfrac(*point) > 0.5 > left.dfrac(*point)
    assert right.dfrac(*point) + left.dfrac(*point) == pytest.approx(1.0, abs=1e-3)
    assert left.look_sign == -1.0 and right.look_sign == 1.0


def test_dateline_footprint_is_a_normal_footprint():
    plain = rs2_footprint(ring(10.0, 19.0), "Ascending")
    wrapped = rs2_footprint(ring(179.9, 19.0), "Ascending")
    assert wrapped.heading_deg == pytest.approx(plain.heading_deg, abs=0.02)
    assert wrapped.swath_km == pytest.approx(plain.swath_km, rel=0.01)
    assert wrapped.dfrac(179.9, 19.0) == pytest.approx(0.5, abs=0.01)
    assert abs(wrapped.lon0) > 170.0  # the centre is not dragged to longitude 0


def test_wkb_and_array_footprints_agree():
    r = ring()
    a, b = rs2_footprint(r, "Ascending"), rs2_footprint(ring_to_wkb(r), "Ascending")
    assert a.heading_deg == pytest.approx(b.heading_deg, abs=1e-9)


def test_ring_with_the_wrong_number_of_corners_is_rejected():
    with pytest.raises(ValueError):
        rs2_footprint(ring()[:3], "Ascending")


def test_orbit_direction_is_required_to_be_known():
    with pytest.raises(ValueError):
        rs2_footprint(ring(), "Sideways")


def test_heading_at_the_centre_is_the_product_heading():
    fp = rs2_footprint(ring(lat0=60.0), "Ascending")
    assert fp.heading_at(fp.lon0, fp.lat0) == pytest.approx(fp.heading_deg, abs=0.01)


def test_heading_turns_across_the_swath_with_the_meridian_convergence():
    """At 60 degrees the heading changes by dx * tan(lat) / R across a 450 km swath."""
    fp = rs2_footprint(ring(lat0=60.0), "Ascending")
    h = math.radians(fp.heading_deg)
    right = (math.cos(h), -math.sin(h))
    far = offset_point(fp.lon0, fp.lat0, 200 * right[0], 200 * right[1])
    expected = math.degrees(200 * math.tan(math.radians(60.0)) / 6371.0)
    # the heading changes by roughly +/- the convergence on the far side, in a fixed sense
    assert abs(fp.heading_at(*far) - fp.heading_deg) == pytest.approx(expected, rel=0.15)


def test_heading_at_is_vectorised():
    fp = rs2_footprint(ring(), "Ascending")
    out = fp.heading_at(np.array([fp.lon0, fp.lon0]), np.array([fp.lat0, fp.lat0]))
    assert out.shape == (2,)


# --- angles -----------------------------------------------------------------------------------


def test_calibrated_beam_gives_all_three_angles():
    r = estimate_rs2_angles(ring(), 10.0, 19.0, "Ascending", "SCWA")
    assert isinstance(r, RS2Angles)
    assert r.calibrated and r.anchor == "beam" and r.n_products > 100
    assert 0.0 < r.elevation_deg < r.incidence_deg < 60.0
    assert r.heading_deg == pytest.approx(ASC_HEADING, abs=0.1)
    assert r.heading_uncertainty_deg == RS2_HEADING_UNCERTAINTY_DEG
    assert r.satellite_height_km == pytest.approx(800.0, abs=20.0)


def test_incidence_grows_from_near_to_far_range():
    r = ring()
    h = math.radians(ASC_HEADING)
    right = (math.cos(h), -math.sin(h))
    values = []
    for x in (-180.0, 0.0, 180.0):
        lon, lat = offset_point(10.0, 19.0, x * right[0], x * right[1])
        values.append(estimate_rs2_angles(r, lon, lat, "Ascending", "SCWA").incidence_deg)
    assert values[0] < values[1] < values[2]


def test_far_edge_incidence_matches_the_calibrated_design_value():
    """SCWA: the far edge is ~42.5 deg of elevation, which is ~47-49 deg of incidence."""
    h = math.radians(ASC_HEADING)
    right = (math.cos(h), -math.sin(h))
    lon, lat = offset_point(10.0, 19.0, 0.97 * SWATH / 2 * right[0], 0.97 * SWATH / 2 * right[1])
    r = estimate_rs2_angles(ring(), lon, lat, "Ascending", "SCWA")
    assert 46.0 < r.incidence_deg < 50.0
    assert r.elevation_deg == pytest.approx(42.0, abs=0.7)


def test_left_looking_swaps_the_incidence_profile():
    r = ring()
    h = math.radians(ASC_HEADING)
    point = offset_point(10.0, 19.0, 150 * math.cos(h), -150 * math.sin(h))  # right of the track
    right = estimate_rs2_angles(r, *point, "Ascending", "SCWA", "Right")
    left = estimate_rs2_angles(r, *point, "Ascending", "SCWA", "Left")
    assert right.incidence_deg > left.incidence_deg
    assert right.look == "Right" and left.look == "Left"


def test_unknown_beam_returns_nan_angles_but_a_heading():
    r = estimate_rs2_angles(ring(), 10.0, 19.0, "Ascending", "NOT_A_BEAM")
    assert not r.calibrated and r.anchor == "none" and r.n_products == 0
    assert np.isnan(r.incidence_deg) and np.isnan(r.elevation_deg)
    assert r.heading_deg == pytest.approx(ASC_HEADING, abs=0.1)


def test_catalogue_incidence_is_an_explicit_flagged_fallback():
    r = estimate_rs2_angles(ring(), 10.0, 19.0, "Ascending", "NOT_A_BEAM", catalogue_incidence=45.0)
    assert r.anchor == "catalogue" and not r.calibrated
    assert np.isfinite(r.incidence_deg) and np.isfinite(r.elevation_deg)
    assert r.incidence_uncertainty_deg >= 0.3
    # a measured beam ignores the catalogue value
    own = estimate_rs2_angles(ring(), 10.0, 19.0, "Ascending", "SCWA", catalogue_incidence=10.0)
    assert own.anchor == "beam"


def test_reference_point_outside_the_swath_raises_or_gives_nan():
    with pytest.raises(ValueError):
        estimate_rs2_angles(ring(), 40.0, 19.0, "Ascending", "SCWA")
    r = estimate_rs2_angles(ring(), 40.0, 19.0, "Ascending", "SCWA", on_outside="nan")
    assert np.isnan(r.incidence_deg) and np.isnan(r.heading_deg)
    assert r.heading_product_deg == pytest.approx(ASC_HEADING, abs=0.1)


def test_unknown_on_outside_is_rejected():
    with pytest.raises(ValueError):
        estimate_rs2_angles(ring(), 10.0, 19.0, "Ascending", "SCWA", on_outside="ignore")


def test_far_north_is_flagged_as_extrapolated():
    r = estimate_rs2_angles(ring(lat0=75.0), 10.0, 75.0, "Ascending", "SCWA")
    assert r.extrapolated
    assert not estimate_rs2_angles(ring(), 10.0, 19.0, "Ascending", "SCWA").extrapolated


def test_shipped_beams_and_height_model():
    beams = load_rs2_beams()["beams"]
    assert {"SCWA", "SCWB", "SCNA", "SCNB"} <= set(beams)
    assert 15.0 < beams["SCWA"]["eps_far_deg"] < 60.0
    for lat in (-50.0, 0.0, 50.0):
        for orbit in ("Ascending", "Descending"):
            assert 780e3 < rs2_satellite_height_m(lat, orbit) < 830e3


def test_ascending_and_descending_see_the_same_geometry():
    """The model has no pass-direction term: mirror footprints give the same angles."""
    asc = estimate_rs2_angles(ring(), 10.0, 19.0, "Ascending", "SCWA")
    desc = estimate_rs2_angles(ring(heading=DESC_HEADING), 10.0, 19.0, "Descending", "SCWA")
    assert desc.incidence_deg == pytest.approx(asc.incidence_deg, abs=0.1)
    assert desc.heading_deg == pytest.approx(DESC_HEADING, abs=0.1)


# --- estimate_geometry ------------------------------------------------------------------------


def test_estimate_geometry_rs2_defaults_to_the_footprint_centre():
    g = estimate_geometry(ring(), mode="RS2", beam="SCWA", orbit_direction="Ascending")
    assert g.mode == "RS2" and g.beam == "SCWA" and g.calibrated
    assert g.heading_deg == pytest.approx(ASC_HEADING, abs=0.1)
    assert g.incidence_deg > g.elevation_deg > 0


def test_estimate_geometry_rs2_accepts_wkb_and_look():
    g = estimate_geometry(
        ring_to_wkb(ring()), mode="RS2", beam="SCWA", orbit_direction="Ascending", look="Left"
    )
    assert np.isfinite(g.incidence_deg)


def test_estimate_geometry_rs2_unknown_beam_needs_the_explicit_fallback():
    kw = dict(mode="RS2", beam="NOT_A_BEAM", orbit_direction="Ascending")
    assert not estimate_geometry(ring(), **kw).calibrated
    assert estimate_geometry(ring(), **kw).incidence_deg is None
    g = estimate_geometry(ring(), catalogue_incidence=45.0, **kw)
    assert np.isfinite(g.incidence_deg) and not g.calibrated


@pytest.mark.parametrize("kwargs", [{"beam": "SCWA"}, {"orbit_direction": "Ascending"}])
def test_estimate_geometry_rs2_needs_beam_and_orbit(kwargs):
    with pytest.raises(ValueError):
        estimate_geometry(ring(), mode="RS2", **kwargs)


# --- table ------------------------------------------------------------------------------------


def _frame(n=3):
    pd = pytest.importorskip("pandas")
    rings = [ring(10.0 + 5 * i, 19.0 + 3 * i) for i in range(n)]
    return pd.DataFrame(
        {
            "geometry": [ring_to_wkb(r) for r in rings],
            "orbitDirection": ["Ascending"] * n,
            "position": ["SCWA", "SCWA", "NOT_A_BEAM"][:n],
            "lookOrientation": ["Right"] * n,
            "incidenceAngle": [45, 45, 50][:n],
        }
    )


def test_add_rs2_angle_columns_adds_the_documented_columns():
    df = _frame()
    out = add_rs2_angle_columns(df)
    assert set(RS2_COLUMNS) <= set(out.columns)
    assert not set(RS2_COLUMNS) & set(df.columns)  # the input is not modified
    assert out["rs2_angles_calibrated"].tolist() == [True, True, False]
    assert out["rs2_anchor"].tolist() == ["beam", "beam", "none"]
    assert out["sar_incidence_angle"].iloc[:2].notna().all()
    assert np.isnan(out["sar_incidence_angle"].iloc[2])
    assert out["sar_ground_heading"].notna().all()
    assert out["rs2_dfrac"].iloc[0] == pytest.approx(0.5, abs=1e-3)


def test_add_rs2_angle_columns_catalogue_fallback_is_opt_in_and_flagged():
    out = add_rs2_angle_columns(_frame(), catalogue_fallback=True)
    assert out["rs2_anchor"].tolist() == ["beam", "beam", "catalogue"]
    assert out["rs2_angles_calibrated"].tolist() == [True, True, False]
    assert out["sar_incidence_angle"].notna().all()


def test_add_rs2_angle_columns_without_look_column_is_right_looking():
    df = _frame(2)
    a = add_rs2_angle_columns(df.drop(columns="lookOrientation"), look=None)
    b = add_rs2_angle_columns(df)
    assert a["sar_incidence_angle"].tolist() == b["sar_incidence_angle"].tolist()


def test_add_rs2_angle_columns_bad_row_is_nan_not_an_error():
    df = _frame()
    df.loc[1, "geometry"] = b""
    out = add_rs2_angle_columns(df)
    assert np.isnan(out["sar_ground_heading"].iloc[1])
    assert out["sar_ground_heading"].iloc[0] == pytest.approx(ASC_HEADING, abs=0.1)
    with pytest.raises(ValueError):
        add_rs2_angle_columns(df, on_error="raise")


def test_add_rs2_angle_columns_reference_point_columns():
    df = _frame(2)
    h = math.radians(ASC_HEADING)
    right = (math.cos(h), -math.sin(h))
    pts = [
        offset_point(10.0 + 5 * i, 19.0 + 3 * i, 100 * right[0], 100 * right[1]) for i in range(2)
    ]
    df["lon"], df["lat"] = [p[0] for p in pts], [p[1] for p in pts]
    centre = add_rs2_angle_columns(df)
    shifted = add_rs2_angle_columns(df, lon="lon", lat="lat")
    assert (shifted["sar_incidence_angle"] > centre["sar_incidence_angle"]).all()


# --- CLI --------------------------------------------------------------------------------------


def test_cli_rs2_json(capsys):
    args = ["rs2", _polygon_json(ring()), "--orbit", "Ascending", "--beam", "SCWA", "--json"]
    assert main(args) == 0
    result = json.loads(capsys.readouterr().out)
    assert result["calibrated"] is True and result["anchor"] == "beam"
    assert result["heading_deg"] == pytest.approx(ASC_HEADING, abs=0.1)
    assert result["incidence_deg"] > result["elevation_deg"] > 0


def test_cli_rs2_unknown_beam_and_catalogue_incidence(capsys):
    base = ["rs2", _polygon_json(ring()), "--orbit", "Ascending", "--beam", "NOPE", "--json"]
    assert main(base) == 0
    assert json.loads(capsys.readouterr().out)["incidence_deg"] is None
    assert main([*base, "--catalogue-incidence", "45"]) == 0
    result = json.loads(capsys.readouterr().out)
    assert result["anchor"] == "catalogue" and result["calibrated"] is False


def test_cli_rs2_text_output(capsys):
    assert main(["rs2", _polygon_json(ring()), "--orbit", "Ascending", "--beam", "SCWA"]) == 0
    out = capsys.readouterr().out
    assert "anchor: beam" in out and "incidence_deg:" in out


def test_cli_rs2_reference_point_outside_is_a_usage_error(capsys):
    args = ["rs2", _polygon_json(ring()), "--orbit", "Ascending", "--beam", "SCWA"]
    with pytest.raises(SystemExit) as exc:
        main([*args, "--lon", "40", "--lat", "19"])
    assert exc.value.code == 2
    assert "outside" in capsys.readouterr().err


def test_cli_rs2_needs_lon_and_lat_together():
    args = ["rs2", _polygon_json(ring()), "--orbit", "Ascending", "--beam", "SCWA", "--lon", "10"]
    with pytest.raises(SystemExit) as exc:
        main(args)
    assert exc.value.code == 2


def test_cli_rs2_look_side_is_honoured(capsys):
    """--look flips near and far: the same point reads a different incidence and dfrac."""
    h = math.radians(ASC_HEADING)
    lon, lat = offset_point(10.0, 19.0, 150 * math.cos(h), -150 * math.sin(h))  # right of the track
    args = ["rs2", _polygon_json(ring()), "--orbit", "Ascending", "--beam", "SCWA", "--json"]
    args += ["--lon", str(lon), "--lat", str(lat)]
    out = {}
    for look in ("Right", "Left"):
        assert main([*args, "--look", look]) == 0
        out[look] = json.loads(capsys.readouterr().out)
        assert out[look]["look"] == look
    assert out["Right"]["dfrac"] + out["Left"]["dfrac"] == pytest.approx(1.0, abs=1e-3)
    assert out["Right"]["incidence_deg"] > out["Left"]["incidence_deg"]
