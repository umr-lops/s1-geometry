"""Validate the footprint heading against the L1 archive geolocation grid.

Truth.  The table written by ``build_rcm_l1_truth.py`` holds, per product, the geolocation of
three image lines (10 %, 50 %, 90 % along track) at ~41 range pixels.  For every range pixel the
geodesic from the 10 % line to the 90 % line is taken on the WGS84 ellipsoid and its heading *at
the midpoint* is the mean of the departure and arrival azimuths (a symmetric chord gives the
local tangent to third order).  The truth heading of a product is the circular mean over range
pixels, i.e. the flight direction at the centre of the scene.  The sign (time order is not stored
in the truth table) is taken from the pass: an ascending RCM pass has a northward component, a
descending one a southward.

Estimate.  ``rcm_footprint(...).heading_deg`` from the catalogue polygon, exactly as production
sees it.  The circular-orbit azimuth (``rcm_expected_heading_deg``) is scored too, as the
yardstick the offset column of the model reports against.

What this does not cover: the truth stops at ~57 N / 44 S, so it says nothing about the polar
footprints (36 % of the catalogue is above 67 deg); and it is one heading per product, so it cannot
see the heading change along a long product.

Usage:
    python scripts/validate_rcm_heading.py [TRUTH.parquet] [OUT.parquet]
        [--catalogue-dir DIR] [--workers 16]
"""

from __future__ import annotations

import argparse
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from pyproj import Geod

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from s1_geometry.rcm import rcm_expected_heading_deg, rcm_footprint  # noqa: E402

CATALOGUE_DIR = Path(
    "/scale/project/lops-siam-sentinel1-workbench/data/ifremer/"
    "metadata_eodms_rcm/daily_parquet_files"
)
GEOD = Geod(ellps="WGS84")
EARTH_RADIUS_KM = 6371.0


def rms(values) -> float:
    """Root mean square of a series or array."""
    return float(np.sqrt(np.mean(np.square(np.asarray(values, dtype=float)))))


def wrap(angle):
    """Signed difference in (-180, 180]."""
    return (np.asarray(angle, dtype=float) + 180.0) % 360.0 - 180.0


def circular_mean(angle_deg):
    a = np.radians(angle_deg)
    return float(np.degrees(np.arctan2(np.sin(a).mean(), np.cos(a).mean())) % 360.0)


def chord_heading(lon1, lat1, lon2, lat2) -> np.ndarray:
    """Heading (deg clockwise from north) at the midpoint of the geodesic 1 -> 2, per element."""
    fwd, back, _ = GEOD.inv(lon1, lat1, lon2, lat2)
    arrive = back + 180.0
    # circular mean of departure and arrival azimuth
    a, b = np.radians(fwd), np.radians(arrive)
    return np.degrees(np.arctan2(np.sin(a) + np.sin(b), np.cos(a) + np.cos(b))) % 360.0


def _chord(first: pd.DataFrame, last: pd.DataFrame):
    """Heading at the midpoint of the geodesic between two image lines, and that midpoint."""
    n = min(len(first), len(last))
    first, last = first.iloc[:n], last.iloc[:n]
    lon1, lat1 = first["lon"].to_numpy(), first["lat"].to_numpy()
    lon2, lat2 = last["lon"].to_numpy(), last["lat"].to_numpy()
    h = chord_heading(lon1, lat1, lon2, lat2)
    return h, lon1 + wrap(lon2 - lon1) / 2.0, (lat1 + lat2) / 2.0  # dateline-safe midpoint


def truth_heading(g: pd.DataFrame, orbit: str) -> dict:
    """Heading truth of one product from its truth-table nodes.

    ``_columns`` / ``_mid`` are the scene-centre heading per range pixel (chord from the first to
    the last sampled line) and the point it belongs to; ``_along`` lists the same for the two
    half chords (first to
    middle line, middle to last), i.e. at about 30 % and 70 % along track.
    """
    lines = np.sort(g["line"].unique())
    rows = [g[g["line"] == ln].sort_values("sample") for ln in lines]
    h, mlon, mlat = _chord(rows[0], rows[-1])
    flip = (np.cos(np.radians(circular_mean(h))) > 0) != (orbit.strip().lower() == "ascending")
    fix = (lambda x: (x + 180.0) % 360.0) if flip else (lambda x: x)
    h = fix(h)
    along = []
    if len(rows) >= 3:
        for a, b in ((rows[0], rows[len(rows) // 2]), (rows[len(rows) // 2], rows[-1])):
            ha, la, pa = _chord(a, b)
            along.append((fix(ha), la, pa))
    mean = circular_mean(h)
    return {
        "heading_truth": mean,
        "truth_swath_spread": float(np.ptp(wrap(h - mean))),
        "truth_lat": float(g["lat"].mean()),
        "_columns": h,
        "_mid": (mlon, mlat),
        "_along": along,
    }


def catalogue_day(day: str, titles: set[str], directory: Path) -> dict[str, tuple]:
    frame = pd.read_parquet(
        directory / f"rcm_{day}.parquet", columns=["title", "geometry", "orbitDirection"]
    )
    frame = frame[frame["title"].isin(titles)]
    return {r.title: (r.geometry, r.orbitDirection) for r in frame.itertuples()}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("truth", type=Path, nargs="?", default=Path("rcm_l1_truth.parquet"))
    parser.add_argument("out", type=Path, nargs="?", default=Path("rcm_heading_validation.parquet"))
    parser.add_argument("--catalogue-dir", type=Path, default=CATALOGUE_DIR)
    parser.add_argument("--workers", type=int, default=16)
    args = parser.parse_args()

    truth = pd.read_parquet(
        args.truth,
        columns=[
            "title",
            "line",
            "sample",
            "lon",
            "lat",
            "satelliteId",
            "beamMnemonic",
            "orbitDirection",
        ],
    )
    by_day: dict[str, set[str]] = {}
    for title in truth["title"].unique():
        stamp = title.split("_")[5]
        by_day.setdefault(f"{stamp[:4]}-{stamp[4:6]}-{stamp[6:8]}", set()).add(title)
    with ThreadPoolExecutor(args.workers) as pool:
        found: dict[str, tuple] = {}
        for part in pool.map(
            lambda kv: catalogue_day(kv[0], kv[1], args.catalogue_dir), by_day.items()
        ):
            found.update(part)

    rows, skipped = [], 0
    for title, g in truth.groupby("title"):
        if title not in found:
            skipped += 1
            continue
        geom, orbit = found[title]
        try:
            fp = rcm_footprint(geom, orbit)
        except ValueError:
            skipped += 1
            continue
        t = truth_heading(g, g["orbitDirection"].iloc[0])
        columns = t.pop("_columns")
        mid_lon, mid_lat = t.pop("_mid")
        along = t.pop("_along")
        point = wrap(fp.heading_deg - columns)  # error a user would see at each range pixel
        t["point_rmse"] = float(np.sqrt(np.mean(point**2)))
        t["point_max"] = float(np.abs(point).max())
        # Meridian convergence across the swath, as shipped in RCMFootprint.heading_at: fit the
        # slope of the truth's change across the swath against the term (1 expected) and score
        # the shipped heading per pixel.
        x_km = (fp.dfrac(mid_lon, mid_lat) - 0.5) * fp.swath_km
        term = np.degrees(x_km / EARTH_RADIUS_KM * np.tan(np.radians(fp.frame.lat0)))
        sign = 1.0 if orbit.strip().lower() == "ascending" else -1.0
        dev = wrap(columns - circular_mean(columns))
        t["conv_slope"] = (
            float(sign * (term @ dev) / (term @ term)) if term @ term > 0 else float("nan")
        )
        t["point_rmse_conv"] = float(
            np.sqrt(np.mean(wrap(fp.heading_at(mid_lon, mid_lat) - columns) ** 2))
        )
        # every sampled point of the scene (three along-track positions x range pixels)
        cells = [wrap(fp.heading_at(mid_lon, mid_lat) - columns)] + [
            wrap(fp.heading_at(lo, la) - ha) for ha, lo, la in along
        ]
        cells = np.concatenate(cells)
        t["cells_rmse"] = float(np.sqrt(np.mean(cells**2)))
        t["cells_max"] = float(np.abs(cells).max())
        expected = rcm_expected_heading_deg(fp.frame.lat0, orbit)
        rows.append(
            {
                "title": title,
                "satellite": g["satelliteId"].iloc[0],
                "beam": g["beamMnemonic"].iloc[0],
                "orbit": orbit,
                "lat": fp.frame.lat0,
                "heading_fp": fp.heading_deg,
                "heading_expected": expected,
                **t,
            }
        )
    out = pd.DataFrame(rows)
    out["err_fp"] = wrap(out["heading_fp"] - out["heading_truth"])
    out["err_expected"] = wrap(out["heading_expected"] - out["heading_truth"])
    out.to_parquet(args.out)

    def stats(x: pd.Series) -> str:
        a = x.abs()
        return (
            f"n={len(x):5d}  bias {x.mean():+.3f}  sd {x.std():.3f}  rmse {rms(x):.3f}  "
            f"p95 {a.quantile(0.95):.3f}  max {a.max():.3f}"
        )

    print(f"{len(out)} products ({skipped} skipped)  -> {args.out}")
    print("footprint heading  - truth :", stats(out["err_fp"]))
    print("circular orbit     - truth :", stats(out["err_expected"]))
    print(
        "truth spread across the swath, median/max:",
        f"{out['truth_swath_spread'].median():.3f} / {out['truth_swath_spread'].max():.3f} deg",
    )
    p, c, k = out["point_rmse"], out["point_rmse_conv"], out["cells_rmse"]
    print(
        "error at an individual range pixel (rmse over products / p95 / max of per-product max):",
        f"{rms(p):.3f} / {p.quantile(0.95):.3f} / {out['point_max'].max():.3f}",
    )
    print(
        "  ... with the convergence term added to the footprint heading:",
        f"{rms(c):.3f} / {c.quantile(0.95):.3f} / {c.max():.3f}  "
        f"(fitted slope, 1 expected: median {out['conv_slope'].median():.3f})",
    )
    print(
        "  ... over every sampled point incl. three along-track positions "
        "(rmse / median per product / p95 / max):",
        f"{rms(k):.3f} / {k.median():.3f} / {k.quantile(0.95):.3f} / {out['cells_max'].max():.3f}",
    )
    out["alat"] = out["lat"].abs()
    out["band"] = pd.cut(out["alat"], [0, 15, 30, 40, 50, 60], right=False)
    for name, col in (("by |lat|", "band"), ("by pass", "orbit"), ("by satellite", "satellite")):
        print(f"\n{name}")
        for k, g in out.groupby(col, observed=True):
            print(f"  {str(k):>14}  footprint: {stats(g['err_fp'])}")
            if col == "band":
                print(
                    f"  {'':>14}  yardstick: {stats(g['err_expected'])}   "
                    f"pixel rmse {rms(g['point_rmse']):.3f} -> "
                    f"with convergence term {rms(g['point_rmse_conv']):.3f}"
                )
    print("\nby beam (20+ products)")
    for k, g in out.groupby("beam"):
        if len(g) >= 20:
            print(f"  {k:>10}  footprint: {stats(g['err_fp'])}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
