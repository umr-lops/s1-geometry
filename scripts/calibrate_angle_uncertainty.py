"""Calibrate the angle uncertainty table: s1-geometry IW vs ESA OCN owiIncidence/ElevationAngle.

Samples soba_matchups OCN Items (footprint corners + pass direction + OCN measurement file) over
the SWOT D0 backfill, evaluates s1-geometry (coarse=True) at a sub-grid of OCN cells inside each
footprint, writes one row per cell and prints the 68th percentile of |residual| per case of
``angles.angle_uncertainty_deg`` (coarse, beyond the far range line, latitude bands), with a
split-half check. Needs soba_matchups (``library_ring``) and the Ifremer archives.
Usage: calibrate_angle_uncertainty.py OUT.parquet [days_step] [items_per_day]
Result 2026-11-28 (step 10, 4 items/day: 448 scenes, 203,000 cells): see UNCERTAINTY_* in
s1_geometry/angles.py.
"""

import glob
import json
import random
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import netCDF4
import numpy as np
import pandas as pd

ROOT = ("/scale/project/lops-siam-sentinel1-workbench/data/ifremer/"
        "soba_matchups_tmp_agrouaze/swot/d0")


def one_item(path):
    from soba_matchups.sar_angles import library_ring

    from s1_geometry import estimate_incidence_elevation

    item = json.loads(Path(path).read_text())
    props = item["properties"]
    direction = props.get("sarmatchup:sar_orbit_direction")
    corners = item["geometry"]["coordinates"][0][:4]
    if direction not in ("ascending", "descending") or len(corners) != 4:
        return []
    href = Path(item["assets"]["sar"]["href"].removeprefix("file://"))
    # OCN Items link the measurement file; older ones the SAFE folder.
    files = [href] if href.suffix == ".nc" else sorted((href / "measurement").glob("*.nc"))
    if not files or not files[0].is_file():
        return []
    safe = files[0].parent.parent
    ring = library_ring(corners, direction)
    with netCDF4.Dataset(files[0]) as d:
        grids = [np.ma.filled(d[v][:].astype(float), np.nan) for v in
                 ("owiLon", "owiLat", "owiIncidenceAngle", "owiElevationAngle")]
    sel = (slice(1, None, 10), slice(1, None, 10))
    rows = []
    for lon, lat, inc, ele in zip(*(g[sel].ravel() for g in grids), strict=True):
        if not np.isfinite([lon, lat, inc, ele]).all():
            continue
        try:
            a = estimate_incidence_elevation(ring, lon, lat, "IW", coarse=True)
        except ValueError:
            continue
        rows.append({"safe": safe.name, "lat": lat, "dfrac": a.dfrac, "r_s_km": a.r_s_km,
                     "coarse": a.coarse, "r_s_offset_km": a.r_s_offset_km,
                     "width_km": a.swath_width_km, "inc": a.incidence_deg, "ele": a.elevation_deg,
                     "ocn_inc": inc, "ocn_ele": ele})
    return rows


def main():
    out, step, per_day = sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 15, \
        int(sys.argv[3]) if len(sys.argv) > 3 else 4
    days = sorted(glob.glob(f"{ROOT}/*/ocn/iw/items"))[::step]
    random.seed(0)
    items = []
    for day in days:
        found = sorted(glob.glob(f"{day}/*.json"))
        items += random.sample(found, min(per_day, len(found)))
    with ProcessPoolExecutor(8) as pool:
        rows = [r for part in pool.map(one_item, items, chunksize=2) for r in part]
    frame = pd.DataFrame(rows)
    frame["d_inc"] = frame.inc - frame.ocn_inc
    frame["d_ele"] = frame.ele - frame.ocn_ele
    frame.to_parquet(out)
    print(f"{len(items)} items, {frame.safe.nunique()} scenes, {len(frame)} cells -> {out}")
    alat = frame.lat.abs()
    frame["case"] = np.where(frame.coarse, "coarse", np.where(frame.dfrac > 1, "beyond_far",
                    np.where(alat <= 65, "lat<=65", np.where(alat <= 74, "65<lat<=74", "lat>74"))))
    q68 = lambda s: s.abs().quantile(0.68)  # noqa: E731
    scenes = np.array(sorted(frame.safe.unique()))
    np.random.default_rng(1).shuffle(scenes)
    half_a, half_b = frame[frame.safe.isin(scenes[::2])], frame[frame.safe.isin(scenes[1::2])]
    table = pd.DataFrame({
        "cells": frame.groupby("case").size(),
        "incidence_p68": frame.groupby("case").d_inc.agg(q68),
        "elevation_p68": frame.groupby("case").d_ele.agg(q68),
    }).round(2)
    print(table.to_string())
    model = half_a.groupby("case").d_inc.agg(q68)
    cover = (half_b.d_inc.abs() <= half_b.case.map(model)).mean()
    print(f"split-half: {100 * cover:.1f} % of the other half within the incidence values")


if __name__ == "__main__":
    main()
