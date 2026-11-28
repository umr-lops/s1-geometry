"""Tests for the s1-geometry command-line interface."""

import json

import pytest

from s1_geometry.cli import main
from tests.rings import ASC_RING, DESC_RING, EW_RING, POLAR_TURN_IW_RING, USER_DESC_RING_CW


def test_heading_inline_geojson(capsys):
    polygon = json.dumps({"type": "Polygon", "coordinates": [ASC_RING]})
    assert main(["heading", polygon, "--lat", "36.592652"]) == 0
    out = capsys.readouterr().out
    assert "orbit_direction: ascending" in out
    assert "heading_deg: 349." in out


def test_heading_inline_geojson_json_output(capsys):
    polygon = json.dumps({"type": "Polygon", "coordinates": [DESC_RING]})
    assert main(["heading", polygon, "--lat", "36.4", "--json"]) == 0
    result = json.loads(capsys.readouterr().out)
    assert result["orbit_direction"] == "descending"
    assert result["ref_lat"] == pytest.approx(36.4)
    assert set(result) == {
        "orbit_direction", "ref_lat", "heading_deg", "heading_uncertainty_deg",
    }


def test_heading_from_a_geojson_file(tmp_path, capsys):
    path = tmp_path / "footprint.geojson"
    path.write_text(json.dumps({"type": "Polygon", "coordinates": [ASC_RING]}))
    assert main(["heading", str(path), "--lat", "36.592652"]) == 0
    assert "orbit_direction: ascending" in capsys.readouterr().out


def test_heading_accepts_a_bare_ring(capsys):
    ring = json.dumps([[lon, lat] for lon, lat in DESC_RING])
    assert main(["heading", ring, "--lat", "36.4"]) == 0
    assert "orbit_direction: descending" in capsys.readouterr().out


def test_heading_product_page_cw_ring_is_descending(capsys):
    # Regression: the CW ring copied from the CDSE product page used to be
    # classified ascending (heading ~350 deg); it is a descending product.
    ring = json.dumps([[lon, lat] for lon, lat in USER_DESC_RING_CW])
    assert main(["heading", ring, "--lat", "46.9"]) == 0
    out = capsys.readouterr().out
    assert "orbit_direction: descending" in out
    assert "heading_deg: 189." in out


def test_heading_rejects_an_unreadable_polygon(capsys):
    with pytest.raises(SystemExit):
        main(["heading", "not-a-polygon-and-not-a-file", "--lat", "36.592652"])


def test_angles_inline_geojson(capsys):
    polygon = json.dumps({"type": "Polygon", "coordinates": [ASC_RING]})
    assert main(["angles", polygon, "--lon", "-74.81", "--lat", "36.59"]) == 0
    out = capsys.readouterr().out
    assert "mode: IW" in out
    assert "incidence_deg:" in out
    assert "elevation_deg:" in out


def test_angles_inline_geojson_json_output(capsys):
    polygon = json.dumps({"type": "Polygon", "coordinates": [DESC_RING]})
    assert main(
        ["angles", polygon, "--lon", "-6.21", "--lat", "36.42", "--mode", "IW", "--json"],
    ) == 0
    result = json.loads(capsys.readouterr().out)
    assert result["mode"] == "IW"
    assert set(result) == {
        "mode", "beam", "ref_lon", "ref_lat", "dfrac",
        "swath_width_km", "r_s_km", "incidence_deg", "elevation_deg", "coarse", "r_s_offset_km",
        "incidence_uncertainty_deg", "elevation_uncertainty_deg",
    }
    assert result["beam"] is None  # IW: no SM beam
    # radar elevation = off-nadir (ESA OCN convention), not 90 - incidence
    assert result["elevation_deg"] != pytest.approx(90.0 - result["incidence_deg"], abs=0.1)
    assert 25.0 <= result["elevation_deg"] <= 45.0


def test_angles_ew_mode(capsys):
    polygon = json.dumps({"type": "Polygon", "coordinates": [EW_RING]})
    assert main(
        ["angles", polygon, "--lon", "-123.10", "--lat", "-70.05", "--mode", "EW"],
    ) == 0
    out = capsys.readouterr().out
    assert "mode: EW" in out
    assert "swath_width_km: 414." in out


def test_angles_rejects_an_ew_ring_passed_as_iw(capsys):
    polygon = json.dumps({"type": "Polygon", "coordinates": [EW_RING]})
    with pytest.raises(SystemExit):
        main(["angles", polygon, "--lon", "-123.10", "--lat", "-70.05"])


def test_angles_rejects_an_unreadable_polygon(capsys):
    with pytest.raises(SystemExit):
        main(["angles", "not-a-polygon-and-not-a-file", "--lon", "0.0", "--lat", "0.0"])


def test_angles_coarse_flag(capsys):
    polygon = json.dumps({"type": "Polygon", "coordinates": [POLAR_TURN_IW_RING]})
    with pytest.raises(SystemExit):
        main(["angles", polygon, "--lon", "89.4", "--lat", "-67.45"])
    capsys.readouterr()
    assert main(["angles", polygon, "--lon", "89.4", "--lat", "-67.45", "--coarse", "--json"]) == 0
    out = json.loads(capsys.readouterr().out)
    assert out["coarse"] is True and out["r_s_offset_km"] > 0.0
    assert main(["angles", polygon, "--lon", "89.4", "--lat", "-67.45", "--coarse"]) == 0
    assert "coarse: r_s" in capsys.readouterr().out
