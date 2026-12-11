"""Validate the RS2 footprint heading against the L1 archive geolocation grid.

Truth.  The table written by ``build_rs2_l1_truth.py`` holds, per product, the geolocation of three
image lines (10 %, 50 %, 90 % along track) at ~41 range pixels.  For every range pixel the geodesic
from one line to another is taken on the WGS84 ellipsoid and its heading at the midpoint is the mean
of the departure and arrival azimuths (a symmetric chord gives the local tangent to third order).
The sign (time order is not stored) comes from the pass: an ascending pass has a northward
component, a descending one a southward.

Estimate.  ``rs2_footprint(...)`` from the catalogue ring of the product, exactly as production sees
it: ``heading_deg`` (the footprint's own, at its centre) and ``heading_at`` (at a point).  The
circular-orbit azimuth is scored too, as the yardstick the offset column of the model reports
against.  A RADARSAT-2 ScanSAR segment is ~520 km long, so unlike RCM the heading turns by up to
a degree along the scene, and ``heading_at`` is scored at three along-track positions.

Usage:
    python scripts/validate_rs2_heading.py [NODES.parquet] [PRODUCTS.parquet] [OUT.parquet]
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from pyproj import Geod

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from s1_geometry.rcm import rcm_expected_heading_deg  # noqa: E402
from s1_geometry.rs2 import RS2_ORBIT_INCLINATION_DEG, rs2_footprint  # noqa: E402

GEOD = Geod(ellps="WGS84")


def rms(values) -> float:
    return float(np.sqrt(np.mean(np.square(np.asarray(values, dtype=float)))))


def wrap(angle):
    return (np.asarray(angle, dtype=float) + 180.0) % 360.0 - 180.0


def circular_mean(angle_deg) -> float:
    a = np.radians(angle_deg)
    return float(np.degrees(np.arctan2(np.sin(a).mean(), np.cos(a).mean())) % 360.0)


def chord(first: pd.DataFrame, last: pd.DataFrame):
    """Heading at the midpoint of the geodesic between two image lines, and that midpoint."""
    n = min(len(first), len(last))
    first, last = first.iloc[:n], last.iloc[:n]
    lon1, lat1 = first["lon"].to_numpy(), first["lat"].to_numpy()
    lon2, lat2 = last["lon"].to_numpy(), last["lat"].to_numpy()
    fwd, back, _ = GEOD.inv(lon1, lat1, lon2, lat2)
    a, b = np.radians(fwd), np.radians(back + 180.0)
    h = np.degrees(np.arctan2(np.sin(a) + np.sin(b), np.cos(a) + np.cos(b))) % 360.0
    return h, lon1 + wrap(lon2 - lon1) / 2.0, (lat1 + lat2) / 2.0


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("nodes", type=Path, nargs="?", default=Path("rs2_l1_truth.parquet"))
    parser.add_argument(
        "products", type=Path, nargs="?", default=Path("rs2_l1_truth_products.parquet")
    )
    parser.add_argument("out", type=Path, nargs="?", default=Path("rs2_heading_validation.parquet"))
    args = parser.parse_args()

    nodes = pd.read_parquet(args.nodes, columns=["title", "line", "sample", "lon", "lat"])
    products = pd.read_parquet(args.products)
    products = products[products["matched"]].set_index("title")
    rows, skipped = [], 0
    for title, g in nodes[nodes["title"].isin(products.index)].groupby("title"):
        r = products.loc[title]
        ring = np.array([[r[f"ring_lon{i}"], r[f"ring_lat{i}"]] for i in range(4)])
        try:
            fp = rs2_footprint(ring, r["pass_direction"], r["antenna_pointing"])
        except ValueError:
            skipped += 1
            continue
        lines = np.sort(g["line"].unique())
        by_line = [g[g["line"] == ln].sort_values("sample") for ln in lines]
        ascending = r["pass_direction"] == "Ascending"
        h, mlon, mlat = chord(by_line[0], by_line[-1])
        flip = (np.cos(np.radians(circular_mean(h))) > 0) != ascending
        fix = (lambda x: (x + 180.0) % 360.0) if flip else (lambda x: x)  # noqa: E731
        h = fix(h)
        cells = [wrap(fp.heading_at(mlon, mlat) - h)]
        mid = len(by_line) // 2
        for a, b in ((by_line[0], by_line[mid]), (by_line[mid], by_line[-1])):
            ha, lo, la = chord(a, b)
            cells.append(wrap(fp.heading_at(lo, la) - fix(ha)))
        cells = np.concatenate(cells)
        truth = circular_mean(h)
        point = wrap(fp.heading_at(mlon, mlat) - h)
        rows.append(
            {
                "title": title,
                "beam": r["beam"],
                "orbit": r["pass_direction"],
                "look": r["antenna_pointing"],
                "lat": fp.lat0,
                "heading_truth": truth,
                "heading_fp": fp.heading_deg,
                "heading_expected": rcm_expected_heading_deg(
                    fp.lat0, r["pass_direction"], RS2_ORBIT_INCLINATION_DEG
                ),
                "point_rmse": rms(point),
                "cells_rmse": rms(cells),
                "cells_max": float(np.abs(cells).max()),
            }
        )
    out = pd.DataFrame(rows)
    out["err_fp"] = wrap(out["heading_fp"] - out["heading_truth"])
    out["err_expected"] = wrap(out["heading_expected"] - out["heading_truth"])
    out.to_parquet(args.out)

    def stats(x) -> str:
        a = np.abs(x)
        return (
            f"n={len(x):4d}  bias {np.mean(x):+.3f}  sd {np.std(x):.3f}  rmse {rms(x):.3f}  "
            f"p95 {np.quantile(a, 0.95):.3f}  max {a.max():.3f}"
        )

    print(f"{len(out)} products ({skipped} skipped)  -> {args.out}")
    print("footprint heading (centre) - truth :", stats(out["err_fp"]))
    print("circular orbit             - truth :", stats(out["err_expected"]))
    p, k = out["point_rmse"], out["cells_rmse"]
    print(
        f"heading_at, range pixels of the middle chord (rmse / p95): {rms(p):.3f} / "
        f"{p.quantile(0.95):.3f}"
    )
    print(
        "heading_at, every sampled point incl. three along-track positions "
        f"(rmse / median per product / p95 / max): {rms(k):.3f} / {k.median():.3f} / "
        f"{k.quantile(0.95):.3f} / {out['cells_max'].max():.3f}"
    )
    out["band"] = pd.cut(out["lat"].abs(), [0, 15, 30, 40, 50, 60], right=False)
    for name, col in (("by |lat|", "band"), ("by pass", "orbit"), ("by look", "look")):
        print(f"\n{name}")
        for key, g in out.groupby(col, observed=True):
            print(
                f"  {str(key):>14}  centre: {stats(g['err_fp'])}"
                f"   cells rmse {rms(g['cells_rmse']):.3f}"
            )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
