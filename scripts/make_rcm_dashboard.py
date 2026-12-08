"""Build the "RCM geometry: method and evaluation" page: one self-contained HTML page that
explains the whole RCM work.

The page (method, how it works, calibration, evaluation, samples, comparison with Sentinel-1)
is rendered from ``scripts/rcm_dashboard_template.html``.  Every RCM number in it is computed
here, from the tables the other RCM scripts write and from the shipped library
(``s1_geometry.rcm``), so the page cannot drift from the code.  Only the Sentinel-1 reference
figures are constants (from ``docs/certification.rst``: ESA L2 OCN truth).

Inputs (``--data``, default ``../data``): ``rcm_heading_validation.parquet``
(validate_rcm_heading.py), ``rcm_lopo_residuals.parquet`` and ``rcm_l1_truth.parquet``
(calibrate_rcm_beams.py, build_rcm_l1_truth.py), ``rcm_catalogue_audit.parquet``
(audit_rcm_catalogue.py), plus the EODMS daily Parquets for the sample footprints.

The default output, ``docs/_extra/rcm_dashboard.html``, is copied to the root of the built site by
``html_extra_path`` (``docs/conf.py``) and linked from ``docs/rcm.rst``.  Read the Docs has none of
the input tables, so the generated page is committed: rerun this script and commit it whenever the
RCM code, the profiles or the validation tables change.

Usage:
    python scripts/make_rcm_dashboard.py [OUT.html] [--data DIR] [--day 2026-01-19]
"""

from __future__ import annotations

import argparse
import datetime as dt
import json
import math
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd

from s1_geometry.rcm import (
    RCM_DFRAC_TOLERANCE,
    RCM_EXTRAPOLATION_MARGIN_DEG,
    RCM_HEADING_VALIDATED_LAT_DEG,
    _rcm_corners,
    estimate_rcm_angles,
    load_rcm_profiles,
    rcm_footprint,
)
from s1_geometry.table import add_rcm_angle_columns

ROOT = Path(__file__).resolve().parents[1]
CATALOGUE_DIR = Path(
    "/scale/project/lops-siam-sentinel1-workbench/data/ifremer/metadata_eodms_rcm/daily_parquet_files"
)
KM_PER_DEG = 2.0 * math.pi * 6371.0 / 360.0
EARTH_RADIUS_KM = 6371.0

# Sentinel-1 reference figures: median per-product RMSE against ESA L2 OCN, from
# docs/certification.rst ("IW and EW: sample of 2026 products", "WV").
S1 = {
    "iw_low": {"incidence": 0.54, "heading": 0.50, "products": 32},
    "ew_low": {"incidence": 1.44, "heading": 0.50, "products": 15},
    "iw_high": {"incidence": 2.5, "heading": 2.5, "products": 9},
    "ew_high": {"incidence": 2.1, "heading": 5.5, "products": 4},
    "wv": {"incidence": 0.036, "elevation": 0.041, "heading": 0.10, "products": 164},
}
LAT_BANDS = [(0, 15), (15, 30), (30, 40), (40, 48), (48, 57)]
HEADING_BANDS = [(0, 15), (15, 30), (30, 40), (40, 50), (50, 60)]


def rms(values) -> float:
    return float(np.sqrt(np.mean(np.square(np.asarray(values, dtype=float)))))


def rounded(obj, digits=5):
    """Recursively round floats so the embedded JSON stays small (NaN becomes null)."""
    if isinstance(obj, float):
        return None if math.isnan(obj) or math.isinf(obj) else round(obj, digits)
    if isinstance(obj, np.floating):
        return rounded(float(obj), digits)
    if isinstance(obj, np.integer):
        return int(obj)
    if isinstance(obj, np.bool_):
        return bool(obj)
    if isinstance(obj, dict):
        return {k: rounded(v, digits) for k, v in obj.items()}
    if isinstance(obj, list | tuple):
        return [rounded(v, digits) for v in obj]
    return obj


def git_commit() -> str:
    """Short hash of HEAD, with ``-dirty`` when tracked files differ from it (so a page built from
    uncommitted work does not claim to come from the commit it merely sits on)."""
    try:
        out = subprocess.run(
            ["git", "describe", "--always", "--dirty", "--abbrev=7"],
            cwd=ROOT,
            capture_output=True,
            text=True,
        )
        return out.stdout.strip() or "unknown"
    except OSError:
        return "unknown"


# --- calibration and LOPO ------------------------------------------------------------------------


def beam_table(profiles: dict) -> list[dict]:
    rows = []
    for beam, e in profiles.items():
        rows.append(
            {
                "beam": beam,
                "products": e["n_products"],
                "nodes": e["n_nodes"],
                "satellites": len(e["satellites"]),
                "lat_min": e["lat_range"][0],
                "lat_max": e["lat_range"][1],
                "fit_inc": e["rmse_incidence"],
                "fit_ele": e["rmse_elevation"],
                "lopo_inc": e.get("lopo_rmse_incidence"),
                "lopo_ele": e.get("lopo_rmse_elevation"),
                "lopo_p95_inc": e.get("lopo_p95_product_rmse_incidence"),
                "inc_near": float(np.polyval(e["incidence"], 0)),
                "inc_far": float(np.polyval(e["incidence"], 1)),
            }
        )
    return sorted(rows, key=lambda r: -r["products"])


def lopo_tables(res: pd.DataFrame, profiles: dict, min_products: int = 50) -> dict:
    """Leave-one-product-out residuals of the beams with ``min_products`` or more products.

    The documented headline (0.078 / 0.069 deg) is over those beams: a beam with a handful of
    products is scored by a fit on almost nothing and would only add noise to the pooled figure.
    """
    big = [b for b, e in profiles.items() if e["n_products"] >= min_products]
    res = res[res.beam.isin(big)].assign(alat=lambda d: d["lat"].abs())
    out = {"by_lat": [], "by_pos": [], "by_sat": []}
    for lo, hi in LAT_BANDS:
        g = res[(res.alat >= lo) & (res.alat < hi)]
        row = {"band": f"{lo}–{hi}", "lo": lo}
        for q in ("incidence", "elevation"):
            x = g[g.quantity == q].resid
            row[q] = rms(x)
            row[q + "_bias"] = float(x.mean())
        row["nodes"] = int((g.quantity == "incidence").sum())
        out["by_lat"].append(row)
    pos = pd.cut(
        res.dfrac,
        [-0.001, 0.2, 0.4, 0.6, 0.8, 1.001],
        labels=["0–0.2 (near)", "0.2–0.4", "0.4–0.6", "0.6–0.8", "0.8–1 (far)"],
    )
    for k, g in res.groupby(pos, observed=True):
        row = {"position": str(k)}
        for q in ("incidence", "elevation"):
            row[q] = rms(g[g.quantity == q].resid)
        out["by_pos"].append(row)
    for s, g in res.groupby("satellite"):
        row = {"satellite": s}
        for q in ("incidence", "elevation"):
            x = g[g.quantity == q].resid
            row[q] = rms(x)
            row[q + "_bias"] = float(x.mean())
        row["nodes"] = int((g.quantity == "incidence").sum())
        out["by_sat"].append(row)
    inc, ele = res[res.quantity == "incidence"].resid, res[res.quantity == "elevation"].resid
    out["overall"] = {
        "incidence": rms(inc),
        "elevation": rms(ele),
        "nodes": len(inc),
        "products": int(res.title.nunique()),
        "beams": int(res.beam.nunique()),
        "min_products": min_products,
    }
    return out


def scansar_comparison(res: pd.DataFrame, profiles: dict, hv: pd.DataFrame) -> dict:
    """Per-product medians on the wide ScanSAR beams, the closest RCM analogue of S1 IW / EW."""
    beams = [
        b
        for b, e in profiles.items()
        if b.startswith(("SC50M", "SCLN")) and "HIPRF" not in b and "lopo_rmse_incidence" in e
    ]
    sub = res[res.beam.isin(beams)]
    per = {}
    for q in ("incidence", "elevation"):
        g = sub[sub.quantity == q]
        per[q] = g.groupby("title").resid.apply(rms)
    out = {
        "beams": sorted(beams),
        "products": int(per["incidence"].shape[0]),
        "incidence": float(per["incidence"].median()),
        "elevation": float(per["elevation"].median()),
    }
    # the S1 way: a straight line between the two edge incidences of the same profile
    inc = sub[sub.quantity == "incidence"].copy()
    c = {b: np.array(profiles[b]["incidence"]) for b in beams}
    p0 = inc.beam.map({b: np.polyval(v, 0.0) for b, v in c.items()})
    p1 = inc.beam.map({b: np.polyval(v, 1.0) for b, v in c.items()})
    fit = np.array([np.polyval(c[b], x) for b, x in zip(inc.beam, inc.dfrac, strict=True)])
    truth = fit + inc.resid.to_numpy()
    line = (p0 + (p1 - p0) * inc.dfrac).to_numpy()
    diff = pd.Series(line - truth, index=inc.index)
    grouped = diff.groupby(inc.title)
    out["linear_incidence"] = float(grouped.apply(rms).median())
    out["linear_bias"] = float(grouped.mean().median())
    h = hv[hv.beam.isin(beams)]
    out["heading_products"] = int(len(h))
    out["heading_point"] = float(h.cells_rmse.median())
    out["heading_product_only"] = float(h.point_rmse.median())
    return out


def heading_tables(hv: pd.DataFrame) -> dict:
    hv = hv.assign(alat=hv.lat.abs())
    out = {"by_lat": [], "by_pass": [], "by_sat": []}
    for lo, hi in HEADING_BANDS:
        g = hv[(hv.alat >= lo) & (hv.alat < hi)]
        if len(g):
            out["by_lat"].append(
                {
                    "band": f"{lo}–{hi}",
                    "n": len(g),
                    "footprint": rms(g.err_fp),
                    "yardstick": rms(g.err_expected),
                    "pixel": rms(g.point_rmse),
                    "pixel_conv": rms(g.point_rmse_conv),
                    "spread": float(g.truth_swath_spread.median()),
                }
            )
    for key, col in (("by_pass", "orbit"), ("by_sat", "satellite")):
        for k, g in hv.groupby(col):
            out[key].append(
                {"name": k, "n": len(g), "bias": float(g.err_fp.mean()), "rmse": rms(g.err_fp)}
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
        "yardstick_max": float(hv.err_expected.abs().max()),
        "pixel": rms(hv.point_rmse),
        "pixel_conv": rms(hv.point_rmse_conv),
        "cells": rms(hv.cells_rmse),
        "cells_median": float(hv.cells_rmse.median()),
        "cells_max": float(hv.cells_max.max()),
        "slope": float(hv.conv_slope.median()),
        "spread_median": float(hv.truth_swath_spread.median()),
        "spread_max": float(hv.truth_swath_spread.max()),
        "satellites": int(hv.satellite.nunique()),
        "beams": int(hv.beam.nunique()),
    }
    return out


def coverage_tables(audit: pd.DataFrame, beams: list[dict]) -> dict:
    by = {b["beam"]: b for b in beams}
    au = audit.assign(alat=audit.lat_mean.abs())
    n = au.beamMnemonic.map({k: v["products"] for k, v in by.items()}).fillna(0)
    lo = au.beamMnemonic.map({k: v["lat_min"] for k, v in by.items()})
    hi = au.beamMnemonic.map({k: v["lat_max"] for k, v in by.items()})
    margin = RCM_EXTRAPOLATION_MARGIN_DEG
    within = (au.lat_mean >= lo - margin) & (au.lat_mean <= hi + margin)
    au["any"] = n > 0
    au["solid"] = (n >= 20) & within
    rows = []
    for lo_, hi_ in [(0, 30), (30, 45), (45, 57), (57, 67), (67, 75), (75, 90.1)]:
        g = au[(au.alat >= lo_) & (au.alat < hi_)]
        rows.append(
            {
                "band": f"{lo_}–{min(hi_, 90):.0f}",
                "products": len(g),
                "share": len(g) / len(au),
                "profile": float(g["any"].mean()),
                "solid": float(g.solid.mean()),
            }
        )
    unc = au[~au["any"]].beamMnemonic.value_counts().head(6)
    return {
        "bands": rows,
        "total": len(au),
        "profile": float(au["any"].mean()),
        "solid": float(au.solid.mean()),
        "above_67": float((au.alat >= 67).mean()),
        "dateline": int(audit.crosses_dateline.sum()),
        "clockwise": int((audit.orientation < 0).sum()) if "orientation" in audit else None,
        "uncovered": [{"beam": k, "products": int(v)} for k, v in unc.items()],
        "beam_incidence_label": audit.groupby("beamMnemonic")
        .incidenceAngle.agg(lambda s: int(s.mode().iat[0]))
        .loc[["SC50MA", "SC50MC", "SC50ME"]]
        .to_dict(),
    }


# --- samples --------------------------------------------------------------------------------------


def _day_of(title: str) -> str:
    stamp = title.split("_")[5]
    return f"{stamp[:4]}-{stamp[4:6]}-{stamp[6:8]}"


def catalogue_rows(titles_by_day: dict[str, set[str]]) -> dict[str, pd.Series]:
    out = {}
    for day, titles in titles_by_day.items():
        df = pd.read_parquet(
            CATALOGUE_DIR / f"rcm_{day}.parquet",
            columns=["title", "geometry", "orbitDirection", "beamMnemonic", "satelliteId"],
        )
        for _, row in df[df.title.isin(titles)].iterrows():
            out[row.title] = row
    return out


def lonlat_of(fp, xy) -> tuple[float, float]:
    """Inverse of the local km frame of ``fp`` (longitude wrapped to [-180, 180])."""
    lon = fp.frame.lon0 + xy[0] / (KM_PER_DEG * math.cos(math.radians(fp.frame.lat0)))
    lat = fp.frame.lat0 + xy[1] / KM_PER_DEG
    return (lon + 180.0) % 360.0 - 180.0, lat


def sample_record(row, label: str, why: str, truth: pd.DataFrame | None, profiles: dict) -> dict:
    """One footprint with everything the page needs to redraw it and recompute its angles."""
    fp = rcm_footprint(row.geometry, row.orbitDirection)
    beam, orbit = row.beamMnemonic, row.orbitDirection
    centre_xy = (fp.near_mid + fp.far_mid) / 2.0
    # what the library answers along the cross-swath line through the centre, for the page to check
    check = []
    for t in np.linspace(0.0, 1.0, 5):
        lon, lat = lonlat_of(fp, centre_xy + (t - 0.5) * fp.swath_km * fp.look)
        a = estimate_rcm_angles(row.geometry, lon, lat, orbit, beam, on_outside="nan")
        check.append(
            {
                "t": float(t),
                "incidence": a.incidence_deg,
                "elevation": a.elevation_deg,
                "heading": a.heading_deg,
            }
        )
    centre = estimate_rcm_angles(
        row.geometry, *lonlat_of(fp, centre_xy), orbit, beam, on_outside="nan"
    )
    prof = profiles.get(beam)
    rec = {
        "id": row.title,
        "label": label,
        "why": why,
        "satellite": row.satelliteId,
        "beam": beam,
        "orbit": orbit,
        "lat0": fp.frame.lat0,
        "lon0": (fp.frame.lon0 + 180) % 360 - 180,
        "swath_km": fp.swath_km,
        "heading": fp.heading_deg,
        "offset": fp.heading_offset_deg,
        "ascending": bool(fp.ascending),
        "corners": fp.corners_xy.tolist(),
        "near": fp.near_mid.tolist(),
        "far": fp.far_mid.tolist(),
        "flight": fp.flight.tolist(),
        "look": fp.look.tolist(),
        "calibrated": centre.calibrated,
        "extrapolated": centre.extrapolated,
        "validated": centre.heading_validated,
        "n_products": centre.n_products,
        "inc_coef": prof["incidence"] if prof else None,
        "ele_coef": prof["elevation"] if prof else None,
        "unc_inc": centre.incidence_uncertainty_deg,
        "unc_ele": centre.elevation_uncertainty_deg,
        "unc_head": centre.heading_uncertainty_deg,
        "crosses_dateline": bool(np.ptp(_rcm_corners(row.geometry)[:, 0]) > 180.0),
        "check": check,
        "truth": [],
    }
    if truth is not None and len(truth):
        g = truth.sample(n=min(len(truth), 140), random_state=0)
        xy = fp.frame.xy(g.lon.to_numpy(), g.lat.to_numpy())
        dfr = fp.dfrac(g.lon.to_numpy(), g.lat.to_numpy())
        rec["truth"] = [
            [float(x), float(y), float(d), float(i), float(e)]
            for (x, y), d, i, e in zip(xy, dfr, g.incidence, g.elevation, strict=True)
        ]
    return rec


def pick_samples(hv: pd.DataFrame, truth: pd.DataFrame, profiles: dict, day: str) -> list[dict]:
    """Seven footprints that each show something different, four with L1 truth and three without."""
    wanted: list[tuple[str, str, str, pd.Series]] = []

    def nearest(beam: str, orbit: str | None, lat: float) -> str:
        g = hv[hv.beam == beam]
        if orbit:
            g = g[g.orbit == orbit]
        return g.loc[(g.lat.abs() - lat).abs().idxmin(), "title"]

    wide = max(
        (b for b in profiles if b.startswith("SCLN")), key=lambda b: profiles[b]["n_products"]
    )
    truth_titles = [
        (
            nearest("SC50MA", "Ascending", 20.0),
            "ScanSAR 50 m, ascending, tropics",
            "The reference case: a wide swath, validated against the L1 grid.",
        ),
        (
            nearest("SC50MC", "Descending", 42.0),
            "ScanSAR 50 m, descending, mid-latitude",
            "Same method, other pass: the near range line is now on the other side.",
        ),
        (
            nearest(wide, None, 30.0),
            f"ScanSAR low-noise ({wide})",
            "The widest swaths: the incidence profile spans about 30 degrees.",
        ),
        (
            nearest("5M1", None, 30.0),
            "Strip-map 5 m (5M1)",
            "A narrow swath: the same code, a profile that barely moves.",
        ),
    ]
    by_day: dict[str, set[str]] = {}
    for title, *_ in truth_titles:
        by_day.setdefault(_day_of(title), set()).add(title)
    rows = catalogue_rows(by_day)
    out = []
    for title, label, why in truth_titles:
        out.append(sample_record(rows[title], label, why, truth[truth.title == title], profiles))
    cat = pd.read_parquet(
        CATALOGUE_DIR / f"rcm_{day}.parquet",
        columns=["title", "geometry", "orbitDirection", "beamMnemonic", "satelliteId"],
    )
    cat["lat"] = [_rcm_corners(g)[:, 1].mean() for g in cat.geometry]
    cat["span"] = [np.ptp(_rcm_corners(g)[:, 0]) for g in cat.geometry]
    arctic = cat[
        (cat.beamMnemonic == "SC50MC") & (cat.orbitDirection == "Descending") & (cat.lat > 70)
    ].iloc[0]
    wanted.append(
        (
            arctic,
            "Arctic ScanSAR (not validated)",
            "Above 57 degrees nothing is validated: the angles come with extrapolated=True.",
        )
    )
    dateline = cat[(cat.span > 180) & cat.beamMnemonic.isin(profiles)].iloc[0]
    wanted.append(
        (
            dateline,
            "Footprint across the dateline",
            "The ring spans +-180 degrees; longitudes are unwrapped so it behaves like any other.",
        )
    )
    uncal = cat[~cat.beamMnemonic.isin(profiles)].iloc[0]
    wanted.append(
        (
            uncal,
            f"Beam without a profile ({uncal.beamMnemonic})",
            "No truth for this beam: the heading is kept, incidence and elevation are withheld.",
        )
    )
    for row, label, why in wanted:
        out.append(sample_record(row, label, why, None, profiles))
    return out


def day_table(day: str, profiles: dict) -> dict:
    """The whole catalogue day through ``add_rcm_angle_columns``, plus two rows per busy beam."""
    cat = pd.read_parquet(
        CATALOGUE_DIR / f"rcm_{day}.parquet",
        columns=[
            "title",
            "geometry",
            "orbitDirection",
            "beamMnemonic",
            "satelliteId",
            "productType",
        ],
    )
    out = add_rcm_angle_columns(cat)
    out["lat"] = [_rcm_corners(g)[:, 1].mean() for g in cat.geometry]
    got = out.sar_incidence_angle.notna()
    summary = {
        "day": day,
        "rows": len(out),
        "with_angles": int(got.sum()),
        "extrapolated": int((got & out.rcm_extrapolated.astype(bool)).sum()),
        "not_extrapolated": int((got & ~out.rcm_extrapolated.astype(bool)).sum()),
        "heading_validated": int((out.lat.abs() <= RCM_HEADING_VALIDATED_LAT_DEG).sum()),
        "beams": int(out.beamMnemonic.nunique()),
        "uncalibrated_beams": sorted(set(out.beamMnemonic) - set(profiles)),
    }
    # the least and the most polar product of each beam: one in range, one out of it
    out["abslat"] = out.lat.abs()
    pick = []
    for _, g in out.groupby("beamMnemonic"):
        g = g.sort_values("abslat")
        pick.append(g.iloc[[0, -1]] if len(g) > 1 else g)
    sample = pd.concat(pick)
    sample["beam_rows"] = sample.beamMnemonic.map(out.beamMnemonic.value_counts())
    sample = sample.sort_values(
        ["beam_rows", "beamMnemonic", "abslat"], ascending=[False, True, True]
    )
    rows = []
    for _, r in sample.head(16).iterrows():
        rows.append(
            {
                "title": r.title,
                "satellite": r.satelliteId,
                "beam": r.beamMnemonic,
                "orbit": r.orbitDirection,
                "lat": r.lat,
                "incidence": r.sar_incidence_angle,
                "elevation": r.sar_elevation_angle,
                "heading": r.sar_ground_heading,
                "offset": r.rcm_heading_offset,
                "calibrated": bool(r.rcm_angles_calibrated),
                "extrapolated": bool(r.rcm_extrapolated),
                "n_products": int(r.rcm_n_products),
                "validated": bool(abs(r.lat) <= RCM_HEADING_VALIDATED_LAT_DEG),
            }
        )
    return {"summary": summary, "rows": rows}


# --- page -----------------------------------------------------------------------------------------


def build_data(data_dir: Path, day: str) -> dict:
    profiles = load_rcm_profiles()
    res = pd.read_parquet(data_dir / "rcm_lopo_residuals.parquet")
    hv = pd.read_parquet(data_dir / "rcm_heading_validation.parquet")
    truth = pd.read_parquet(
        data_dir / "rcm_l1_truth.parquet",
        columns=["title", "lon", "lat", "incidence", "elevation", "satelliteId"],
    )
    audit = pd.read_parquet(
        data_dir / "rcm_catalogue_audit.parquet",
        columns=["beamMnemonic", "lat_mean", "crosses_dateline", "orientation", "incidenceAngle"],
    )
    beams = beam_table(profiles)
    n_products_archive = len((data_dir / "rcm_l1_products.txt").read_text().splitlines())
    return {
        "meta": {
            "generated": dt.date.today().isoformat(),
            "commit": git_commit(),
            "day": day,
            "truth_products": int(truth.title.nunique()),
            "truth_nodes": len(truth),
            "archive_listing": n_products_archive,
            "beams_profiled": len(profiles),
            "constants": {
                "dfrac_tolerance": RCM_DFRAC_TOLERANCE,
                "extrapolation_margin": RCM_EXTRAPOLATION_MARGIN_DEG,
                "heading_validated_lat": RCM_HEADING_VALIDATED_LAT_DEG,
                "earth_radius_km": EARTH_RADIUS_KM,
            },
        },
        "beams": beams,
        "lopo": lopo_tables(res, profiles),
        "heading": heading_tables(hv),
        "coverage": coverage_tables(audit, beams),
        "scansar": scansar_comparison(res, profiles, hv),
        "s1": S1,
        "samples": pick_samples(hv, truth, profiles, day),
        "day": day_table(day, profiles),
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "out", type=Path, nargs="?", default=ROOT / "docs" / "_extra" / "rcm_dashboard.html"
    )
    parser.add_argument("--data", type=Path, default=ROOT.parent / "data")
    parser.add_argument("--day", default="2026-01-19", help="catalogue day for the sample table")
    parser.add_argument(
        "--template", type=Path, default=Path(__file__).with_name("rcm_dashboard_template.html")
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
