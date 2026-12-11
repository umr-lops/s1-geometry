"""Build the "RS2 geometry: method and evaluation" page: one self-contained HTML page.

The page (problem, how it works, calibration, evaluation, what the catalogue covers, samples,
limits) is rendered from ``scripts/rs2_dashboard_template.html``.  Every RS2 number in it is
computed here, from the tables the other RS2 scripts write and from the shipped library
(``s1_geometry.rs2``), so the page cannot drift from the code.

Inputs (``--data``, default ``../data``): ``rs2_heading_validation.parquet``
(validate_rs2_heading.py), ``rs2_lopo_residuals.parquet`` (calibrate_rs2_beams.py
``--dump-residuals``), ``rs2_l1_truth.parquet`` and ``rs2_l1_truth_products.parquet``
(build_rs2_l1_truth.py), ``rs2_catalogue_audit.parquet`` (audit_rs2_catalogue.py), plus the EODMS
daily Parquets for the catalogue samples and the sample day.

The default output, ``docs/_extra/rs2_dashboard.html``, is copied to the root of the built site by
``html_extra_path`` (``docs/conf.py``) and linked from ``docs/rs2.rst``.  Read the Docs has none of
the input tables, so the generated page is committed: rerun this script and commit it whenever the
RS2 code, the beam constants or the validation tables change.

Usage:
    python scripts/make_rs2_dashboard.py [OUT.html] [--data DIR] [--day 2026-12-01]
"""

from __future__ import annotations

import argparse
import datetime as dt
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
from make_rcm_dashboard import git_commit, rms, rounded

from s1_geometry.rcm import _rcm_corners
from s1_geometry.rs2 import (
    _WGS84_E2,
    RS2_CATALOGUE_ANCHOR_UNCERTAINTY_DEG,
    RS2_CATALOGUE_FAR_EDGE_OFFSET_DEG,
    RS2_DFRAC_TOLERANCE,
    RS2_EXTRAPOLATION_MARGIN_DEG,
    RS2_HEADING_UNCERTAINTY_DEG,
    RS2_ORBIT_INCLINATION_DEG,
    RS2_VALIDATED_LAT_RANGE_DEG,
    _enu,
    _normalise,
    estimate_rs2_angles,
    load_rs2_beams,
    rs2_footprint,
    rs2_satellite_height_m,
)
from s1_geometry.table import add_rs2_angle_columns

ROOT = Path(__file__).resolve().parents[1]
CATALOGUE_DIR = Path(
    "/scale/project/lops-siam-sentinel1-workbench/data/ifremer/metadata_eodms_rs2/daily_parquet_files"
)
EARTH_RADIUS_KM = 6371.0
LAT_BANDS = [(0, 15), (15, 30), (30, 45), (45, 60)]
CAT_BANDS = [(0, 30), (30, 45), (45, 57), (57, 67), (67, 75), (75, 90.1)]
CURVE_POINTS = 41  # samples across the swath, dfrac = 0, 0.025, ..., 1
CATALOGUE_COLUMNS = ["title", "geometry", "orbitDirection", "position", "lookOrientation"]


# --- evaluation tables ---------------------------------------------------------------------------


def heading_tables(hv: pd.DataFrame) -> dict:
    hv = hv.assign(alat=hv.lat.abs())
    out = {"by_lat": [], "by_group": []}
    for lo, hi in LAT_BANDS:
        g = hv[(hv.alat >= lo) & (hv.alat < hi)]
        if len(g):
            out["by_lat"].append(
                {
                    "band": f"{lo}–{hi}",
                    "n": len(g),
                    "footprint": rms(g.err_fp),
                    "yardstick": rms(g.err_expected),
                    "point": rms(g.point_rmse),
                    "cells": rms(g.cells_rmse),
                }
            )
    for col, label in (("orbit", "pass"), ("look", "look")):
        for k, g in hv.groupby(col):
            out["by_group"].append(
                {
                    "group": f"{label}: {k}",
                    "n": len(g),
                    "bias": float(g.err_fp.mean()),
                    "rmse": rms(g.err_fp),
                    "cells": rms(g.cells_rmse),
                }
            )
    edges = np.linspace(-0.1, 0.1, 21)
    counts, _ = np.histogram(np.clip(hv.err_fp, -0.0999, 0.0999), bins=edges)
    out["hist"] = {"edges": edges.tolist(), "counts": counts.tolist()}
    a = hv.err_fp.abs()
    out["overall"] = {
        "n": len(hv),
        "bias": float(hv.err_fp.mean()),
        "rmse": rms(hv.err_fp),
        "p95": float(a.quantile(0.95)),
        "max": float(a.max()),
        "yardstick_rmse": rms(hv.err_expected),
        "point": rms(hv.point_rmse),
        "cells": rms(hv.cells_rmse),
        "cells_max": float(hv.cells_max.max()),
        "left": int((hv.look == "Left").sum()),
        "left_rmse": rms(hv[hv.look == "Left"].err_fp) if (hv.look == "Left").any() else None,
        "beams": sorted(hv.beam.unique().tolist()),
    }
    return out


def lopo_tables(res: pd.DataFrame, beams: dict) -> dict:
    res = res.assign(alat=res.lat.abs())
    out = {"by_lat": [], "by_pos": [], "by_group": [], "by_beam": []}
    for lo, hi in LAT_BANDS:
        g = res[(res.alat >= lo) & (res.alat < hi)]
        if len(g):
            out["by_lat"].append(
                {
                    "band": f"{lo}–{hi}",
                    "nodes": len(g),
                    "products": int(g.title.nunique()),
                    "incidence": rms(g.res_incidence),
                    "elevation": rms(g.res_elevation),
                    "bias": float(g.res_incidence.mean()),
                }
            )
    pos = pd.cut(
        res.dfrac,
        [-0.5, 0.2, 0.4, 0.6, 0.8, 1.5],
        labels=["0–0.2 (near)", "0.2–0.4", "0.4–0.6", "0.6–0.8", "0.8–1 (far)"],
    )
    for k, g in res.groupby(pos, observed=True):
        out["by_pos"].append(
            {
                "position": str(k),
                "incidence": rms(g.res_incidence),
                "elevation": rms(g.res_elevation),
            }
        )
    for k, g in res.groupby(res.ascending.map({True: "Ascending", False: "Descending"})):
        out["by_group"].append(
            {
                "group": k,
                "nodes": len(g),
                "incidence": rms(g.res_incidence),
                "elevation": rms(g.res_elevation),
                "bias": float(g.res_incidence.mean()),
            }
        )
    for beam, e in beams.items():
        g = res[res.beam == beam]
        out["by_beam"].append(
            {
                "beam": beam,
                "products": e["n_products"],
                "lat_min": e["lat_range"][0],
                "lat_max": e["lat_range"][1],
                "eps_far": e["eps_far_deg"],
                "far_incidence": e["far_incidence_deg"],
                "catalogue_incidence": e["catalogue_incidence"],
                "fit_inc": e["rmse_incidence"],
                "fit_ele": e["rmse_elevation"],
                "lopo_inc": e.get("lopo_rmse_incidence"),
                "lopo_ele": e.get("lopo_rmse_elevation"),
                "residual_nodes": len(g),
            }
        )
    out["overall"] = {
        "incidence": rms(res.res_incidence),
        "elevation": rms(res.res_elevation),
        "bias": float(res.res_incidence.mean()),
        "nodes": len(res),
        "products": int(res.title.nunique()),
        "beams": sorted(res.beam.unique().tolist()),
    }
    return out


def height_tables(truth: pd.DataFrame, products: pd.DataFrame, model: dict) -> dict:
    """Satellite height of the truth nodes against latitude, and the model that replaces them."""
    t = truth.merge(products[["title", "pass_direction"]], on="title", how="inner")
    t = t.assign(h=t.sat_height / 1e3, bin=(t.lat / 5).round() * 5)
    series = {}
    for orbit, g in t.groupby("pass_direction"):
        b = g.groupby("bin").h.agg(["mean", "count"]).query("count >= 20")
        lats = np.arange(-60, 61, 2.5)
        series[orbit] = {
            "points": [[float(k), float(r["mean"]), int(r["count"])] for k, r in b.iterrows()],
            "model": [[float(x), float(rs2_satellite_height_m(x, orbit) / 1e3)] for x in lats],
        }
    # the model against every node (the height rmse the calibration reports)
    pred = np.array(
        [
            rs2_satellite_height_m(lat, orbit) / 1e3
            for lat, orbit in zip(t.lat, t.pass_direction, strict=True)
        ]
    )
    return {
        "series": series,
        "rmse_km": rms(pred - t.h),
        "nodes": len(t),
        "calibration_rmse_km": model["orbit"]["height_rmse_m"] / 1e3,
        "coefficients": model["orbit"]["height_coefficients_m"],
        "inclination": model["orbit"]["inclination_deg"],
    }


def anchor_scores(truth: pd.DataFrame, products: pd.DataFrame) -> list[dict]:
    """The public estimator on the middle line of every matched product, calibrated and fallback.

    Both columns are scored on the four beams their constants came from (and the fallback offset
    was derived from), so neither is an independent check: it shows how far the flagged estimate
    sits from the calibrated one, not how good it is on a beam never seen.
    """
    prod = products[products.matched & (products.ring_cover > 0)].set_index("title")
    no_beams = load_rs2_beams()
    rows = []
    for title, g in truth.groupby("title"):
        if title not in prod.index:
            continue
        p = prod.loc[title]
        lines = np.sort(g.line.unique())
        mid = g[g.line == lines[len(lines) // 2]]
        ring = np.array([[p[f"ring_lon{i}"], p[f"ring_lat{i}"]] for i in range(4)])
        for kind, cat in (("beam", None), ("catalogue", p.catalogue_incidence)):
            # the fallback is scored with the beam constants removed, or the library would prefer
            # the measured one
            profiles = {"orbit": no_beams["orbit"], "beams": {}} if cat is not None else None
            for lon, lat, inc, ele in zip(
                mid.lon, mid.lat, mid.incidence, mid.elevation, strict=True
            ):
                try:
                    r = estimate_rs2_angles(
                        ring,
                        lon,
                        lat,
                        p.pass_direction,
                        p.beam,
                        p.antenna_pointing,
                        catalogue_incidence=cat,
                        on_outside="nan",
                        profiles=profiles,
                    )
                except ValueError:
                    continue
                if math.isfinite(r.incidence_deg):
                    rows.append(
                        {
                            "beam": p.beam,
                            "kind": kind,
                            "title": title,
                            "dinc": r.incidence_deg - inc,
                            "dele": r.elevation_deg - ele,
                        }
                    )
    df = pd.DataFrame(rows)
    out = []
    for beam, g in df.groupby("beam"):
        row = {"beam": beam, "products": int(g.title.nunique())}
        for kind in ("beam", "catalogue"):
            k = g[g.kind == kind]
            row[kind + "_rmse"] = rms(k.dinc) if len(k) else None
            row[kind + "_bias"] = float(k.dinc.mean()) if len(k) else None
            row["points"] = int(len(k))
        out.append(row)
    return sorted(out, key=lambda r: -r["products"])


# --- the catalogue -------------------------------------------------------------------------


def catalogue_tables(audit: pd.DataFrame, beams: dict) -> dict:
    lo_v, hi_v = RS2_VALIDATED_LAT_RANGE_DEG
    n = len(audit)
    cal = audit.position.isin(beams)
    by = audit.groupby("position")
    top = by.size().sort_values(ascending=False)
    positions = []
    for pos, count in top.head(18).items():
        g = by.get_group(pos)
        positions.append(
            {
                "position": pos,
                "products": int(count),
                "share": count / n,
                "left": float((g.lookOrientation == "Left").mean()),
                "incidence_label": int(g.incidenceAngle.mode().iat[0]),
                "calibrated": pos in beams,
                "mode": str(g.beamMode.mode().iat[0]),
            }
        )
    within = pd.Series(False, index=audit.index)
    for beam, e in beams.items():
        if e["n_products"] >= 20:
            within |= (
                (audit.position == beam)
                & (audit.lat_mean >= e["lat_range"][0] - RS2_EXTRAPOLATION_MARGIN_DEG)
                & (audit.lat_mean <= e["lat_range"][1] + RS2_EXTRAPOLATION_MARGIN_DEG)
            )
    au = audit.assign(alat=audit.lat_mean.abs(), cal=cal, solid=within)
    bands = []
    for lo, hi in CAT_BANDS:
        g = au[(au.alat >= lo) & (au.alat < hi)]
        bands.append(
            {
                "band": f"{lo}–{min(hi, 90):.0f}",
                "share": len(g) / n,
                "beam": float(g.cal.mean()),
                "solid": float(g.solid.mean()),
            }
        )
    left = audit.lookOrientation == "Left"
    return {
        "total": n,
        "positions_total": int(audit.position.nunique()),
        "positions": positions,
        "bands": bands,
        "calibrated_share": float(cal.mean()),
        "solid_share": float(within.mean()),
        "in_range_share": float(((audit.lat_mean >= lo_v) & (audit.lat_mean <= hi_v)).mean()),
        "above_67": float((au.alat >= 67).mean()),
        "left": int(left.sum()),
        "left_share": float(left.mean()),
        "dateline": int(audit.crosses_dateline.sum()),
        "clockwise": int((audit.orientation < 0).sum()),
        "span": [
            str(audit.acquisitionStartDate.min())[:10],
            str(audit.acquisitionStartDate.max())[:10],
        ],
        "uncovered": [
            {"position": k, "products": int(v)}
            for k, v in top[~top.index.isin(beams)].head(6).items()
        ],
    }


# --- samples -------------------------------------------------------------------------------


def _lonlat_of(vec: np.ndarray) -> tuple[float, float]:
    """Inverse of ``_unit``: (lon, geodetic lat) of a geocentric direction."""
    lon = math.degrees(math.atan2(vec[1], vec[0]))
    lat_c = math.asin(max(-1.0, min(1.0, vec[2])))
    return lon, math.degrees(math.atan(math.tan(lat_c) / (1.0 - _WGS84_E2)))


def _plane(fp, v: np.ndarray) -> np.ndarray:
    """Local gnomonic (east, north) km of unit vectors ``v`` about the footprint centre."""
    east, north = _enu(fp.centre)
    depth = np.maximum(v @ fp.centre, 1e-9)
    return np.stack([(v @ east) / depth, (v @ north) / depth], axis=-1) * EARTH_RADIUS_KM


def sample_record(geom, orbit, look, beam, label, why, truth, catalogue_incidence=None) -> dict:
    """One footprint with everything the page needs to draw it and read the library's answers."""
    fp = rs2_footprint(geom, orbit, look)
    east, north = _enu(fp.centre)
    far = _normalise(fp.pole - (fp.pole @ fp.centre) * fp.centre)  # toward the far range
    plane_far = np.array([far @ east, far @ north])
    plane_flight = np.array([fp.flight @ east, fp.flight @ north])
    xi_centre = math.asin(float(np.clip(fp.pole @ fp.centre, -1.0, 1.0)))

    def curve(fallback: bool) -> list[dict]:
        out = []
        # the great circle through the centre along ``far``: its cross-track angle is xi_centre + a
        for t in np.linspace(0.0, 1.0, CURVE_POINTS):
            a = fp.xi_near + t * fp.delta_xi - xi_centre
            p = fp.centre * math.cos(a) + far * math.sin(a)
            lon, lat = _lonlat_of(p)
            kw = {"catalogue_incidence": catalogue_incidence} if fallback else {}
            try:
                r = estimate_rs2_angles(geom, lon, lat, orbit, beam, look, on_outside="nan", **kw)
            except ValueError:
                continue
            if not math.isfinite(r.dfrac):
                continue
            x, y = _plane(fp, p)
            out.append(
                {
                    "x": float(x),
                    "y": float(y),
                    "dfrac": r.dfrac,
                    "inc": r.incidence_deg,
                    "ele": r.elevation_deg,
                    "head": r.heading_deg,
                }
            )
        return out

    centre = estimate_rs2_angles(geom, fp.lon0, fp.lat0, orbit, beam, look, on_outside="nan")
    base = curve(False)
    alt = curve(True) if catalogue_incidence is not None else None
    if alt is not None and centre.anchor == "none":
        centre_fb = estimate_rs2_angles(
            geom, fp.lon0, fp.lat0, orbit, beam, look, catalogue_incidence=catalogue_incidence
        )
    else:
        centre_fb = None
    rec = {
        "label": label,
        "why": why,
        "beam": beam,
        "orbit": orbit,
        "look": look,
        "lat0": fp.lat0,
        "lon0": fp.lon0,
        "swath_km": fp.swath_km,
        "heading": fp.heading_deg,
        "offset": fp.heading_offset_deg,
        "corners": _plane(fp, fp.corners).tolist(),
        "flight": plane_flight.tolist(),
        "far": plane_far.tolist(),
        "anchor": centre.anchor,
        "calibrated": centre.calibrated,
        "extrapolated": centre.extrapolated,
        "n_products": centre.n_products,
        "unc_inc": centre.incidence_uncertainty_deg,
        "unc_ele": centre.elevation_uncertainty_deg,
        "unc_head": centre.heading_uncertainty_deg,
        "heading_validated": centre.heading_validated,
        "crosses_dateline": bool(np.ptp(_rcm_corners(geom)[:, 0]) > 180.0),
        "catalogue_incidence": catalogue_incidence,
        "curve": base,
        "fallback_curve": alt,
        "fallback_unc": RS2_CATALOGUE_ANCHOR_UNCERTAINTY_DEG if alt else None,
        "fallback_centre": None
        if centre_fb is None
        else {"inc": centre_fb.incidence_deg, "ele": centre_fb.elevation_deg},
        "truth": [],
    }
    if truth is not None and len(truth):
        g = truth.sample(n=min(len(truth), 140), random_state=0)
        v = _unit_of(g.lon.to_numpy(), g.lat.to_numpy())
        xy = _plane(fp, v)
        dfr = fp.dfrac(g.lon.to_numpy(), g.lat.to_numpy())
        rec["truth"] = [
            [float(x), float(y), float(d), float(i), float(e)]
            for (x, y), d, i, e in zip(xy, dfr, g.incidence, g.elevation, strict=True)
        ]
    return rec


def _unit_of(lon, lat):
    from s1_geometry.rs2 import _unit

    return _unit(lon, lat)


def _ring(p) -> np.ndarray:
    return np.array([[p[f"ring_lon{i}"], p[f"ring_lat{i}"]] for i in range(4)])


def catalogue_day(day: str) -> pd.DataFrame:
    return pd.read_parquet(
        CATALOGUE_DIR / f"rs2_{day}.parquet", columns=[*CATALOGUE_COLUMNS, "incidenceAngle"]
    )


def pick_samples(truth: pd.DataFrame, products: pd.DataFrame, beams: dict, day: str) -> list[dict]:
    m = products[products.matched & (products.beam == "SCWA") & (products.ring_cover > 0)].copy()
    m["alat"] = m.lat_mean.abs()
    nodes = {t: g for t, g in truth.groupby("title")}

    def nearest(frame, lat):
        return frame.loc[(frame.lat_mean - lat).abs().idxmin()]

    def from_truth(p, label, why):
        return sample_record(
            _ring(p), p.pass_direction, p.antenna_pointing, p.beam, label, why, nodes.get(p.title)
        )

    asc = m[(m.pass_direction == "Ascending") & (m.antenna_pointing == "Right")]
    desc = m[(m.pass_direction == "Descending") & (m.antenna_pointing == "Right")]
    left = m[m.antenna_pointing == "Left"]
    out = [
        from_truth(
            nearest(asc, 15.0),
            "ScanSAR Wide, ascending, tropics",
            "The reference case: this beam is 534 of 540 truth products. Dots are L1 truth nodes.",
        ),
        from_truth(
            nearest(desc, 45.0),
            "ScanSAR Wide, descending, mid-latitude",
            "Other pass: the first image pixel is now the far range, the model does not care.",
        ),
        from_truth(
            left.loc[left.alat.idxmin()],
            "ScanSAR Wide, left-looking",
            "The antenna points left, so near and far swap sides (2.5% of the catalogue).",
        ),
        from_truth(
            m.loc[m.lat_mean.idxmax()],
            "ScanSAR Wide, highest latitude with truth",
            "The most northern truth product: the top of what is validated.",
        ),
    ]
    cat = catalogue_day(day)
    cat["lat"] = [_rcm_corners(g)[:, 1].mean() for g in cat.geometry]
    cat["span"] = [np.ptp(_rcm_corners(g)[:, 0]) for g in cat.geometry]

    def from_cat(row, label, why):
        return sample_record(
            row.geometry,
            row.orbitDirection,
            row.lookOrientation,
            row.position,
            label,
            why,
            None,
            catalogue_incidence=float(row.incidenceAngle),
        )

    arctic = cat[(cat.position == "SCWA") & (cat.lat.abs() > 66)]
    if len(arctic):
        out.append(
            from_cat(
                arctic.iloc[0],
                "ScanSAR Wide, Arctic (not validated)",
                "Above 57 degrees there is no truth: the angles come with extrapolated=True.",
            )
        )
    dateline = cat[(cat.span > 180) & cat.position.isin(beams)]
    if len(dateline):
        out.append(
            from_cat(
                dateline.iloc[0],
                "Footprint across the dateline",
                "The ring spans +-180 degrees; the sphere frame treats it like any other.",
            )
        )
    other = cat[~cat.position.isin(beams)]
    busiest = other.position.value_counts().index[0]
    out.append(
        from_cat(
            other[other.position == busiest].iloc[0],
            f"Beam without a constant ({busiest})",
            "No L1 truth for this beam: the heading is kept, incidence and elevation are withheld. "
            "The dashed curve is the opt-in catalogue estimate, which is not validated.",
        )
    )
    return out


def day_table(day: str, beams: dict) -> dict:
    cat = catalogue_day(day)
    out = add_rs2_angle_columns(cat)
    fb = add_rs2_angle_columns(cat, catalogue_fallback=True)
    out["lat"] = [_rcm_corners(g)[:, 1].mean() for g in cat.geometry]
    by = out.groupby("position")
    rows = []
    for pos, g in sorted(by, key=lambda kv: -len(kv[1]))[:14]:
        idx = g.index
        rows.append(
            {
                "position": pos,
                "rows": len(g),
                "left": int((g.lookOrientation == "Left").sum()),
                "calibrated": pos in beams,
                "with_angles": int(g.sar_incidence_angle.notna().sum()),
                "with_fallback": int(fb.loc[idx, "sar_incidence_angle"].notna().sum()),
                "extrapolated": int(g.rs2_extrapolated.sum()),
                "lat_min": float(g.lat.min()),
                "lat_max": float(g.lat.max()),
            }
        )
    return {
        "day": day,
        "rows": len(out),
        "positions": int(out.position.nunique()),
        "left": int((out.lookOrientation == "Left").sum()),
        "with_angles": int(out.sar_incidence_angle.notna().sum()),
        "with_fallback": int(fb.sar_incidence_angle.notna().sum()),
        "heading": int(out.sar_ground_heading.notna().sum()),
        "extrapolated": int(out.rs2_extrapolated.sum()),
        "table": rows,
    }


# --- page ----------------------------------------------------------------------------------


def build_data(data_dir: Path, day: str) -> dict:
    model = load_rs2_beams()
    beams = model["beams"]
    res = pd.read_parquet(data_dir / "rs2_lopo_residuals.parquet")
    hv = pd.read_parquet(data_dir / "rs2_heading_validation.parquet")
    truth = pd.read_parquet(data_dir / "rs2_l1_truth.parquet")
    products = pd.read_parquet(data_dir / "rs2_l1_truth_products.parquet")
    audit = pd.read_parquet(
        data_dir / "rs2_catalogue_audit.parquet",
        columns=[
            "position",
            "beamMode",
            "lookOrientation",
            "lat_mean",
            "crosses_dateline",
            "orientation",
            "incidenceAngle",
            "acquisitionStartDate",
        ],
    )
    matched = products[products.matched]
    prod = products.assign(sat_dh=products.sat_height_geo_km - products.sat_height_xml_km)
    # pixel 0 is the far edge on some passes, so compare the two edges as a sorted pair
    geo = np.sort(matched[["inc_first_pixel_geo", "inc_last_pixel_geo"]].to_numpy(), axis=1)
    xml = np.sort(matched[["inc_near_xml", "inc_far_xml"]].to_numpy(), axis=1)
    edge = pd.Series(np.abs(geo - xml).ravel())
    return {
        "meta": {
            "generated": dt.date.today().isoformat(),
            "commit": git_commit(),
            "day": day,
            "archive_listing": len((data_dir / "rs2_l1_products.txt").read_text().splitlines()),
            "readable": int(len(products)),
            "truth_products": int(truth.title.nunique()),
            "truth_nodes": len(truth),
            "matched": int(matched.shape[0]),
            "left_products": int((matched.antenna_pointing == "Left").sum()),
            # measured while the model was developed, with a flat local frame for the cross-track
            # coordinate instead of the sphere; the shipped code cannot reproduce it
            "flat_frame": {"incidence": 0.121, "elevation": 0.101},
            "beams_calibrated": len(beams),
            "reader": {
                "edge_incidence_mean_abs": float(edge.mean()),
                "edge_incidence_max": float(edge.max()),
                "sat_height_bias_km": float(prod.sat_dh.mean()),
                "sat_height_sd_km": float(prod.sat_dh.std()),
                "overlap_median": float(matched.overlap.median()),
            },
            "constants": {
                "dfrac_tolerance": RS2_DFRAC_TOLERANCE,
                "extrapolation_margin": RS2_EXTRAPOLATION_MARGIN_DEG,
                "validated_lat": list(RS2_VALIDATED_LAT_RANGE_DEG),
                "heading_uncertainty": RS2_HEADING_UNCERTAINTY_DEG,
                "far_edge_offset": RS2_CATALOGUE_FAR_EDGE_OFFSET_DEG,
                "anchor_uncertainty": RS2_CATALOGUE_ANCHOR_UNCERTAINTY_DEG,
                "inclination": RS2_ORBIT_INCLINATION_DEG,
            },
        },
        "heading": heading_tables(hv),
        "lopo": lopo_tables(res, beams),
        "height": height_tables(truth, products, model),
        "anchors": anchor_scores(truth, products),
        "catalogue": catalogue_tables(audit, beams),
        "samples": pick_samples(truth, products, beams, day),
        "day": day_table(day, beams),
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "out", type=Path, nargs="?", default=ROOT / "docs" / "_extra" / "rs2_dashboard.html"
    )
    parser.add_argument("--data", type=Path, default=ROOT.parent / "data")
    parser.add_argument("--day", default="2026-12-01", help="catalogue day for the samples")
    parser.add_argument(
        "--template", type=Path, default=Path(__file__).with_name("rs2_dashboard_template.html")
    )
    args = parser.parse_args()

    data = rounded(build_data(args.data, args.day))
    payload = json.dumps(data, separators=(",", ":"), ensure_ascii=True)
    html = args.template.read_text().replace("/*__DATA__*/null", payload)
    args.out.write_text(html)
    print(f"-> {args.out} ({len(html) / 1024:.0f} KB)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
