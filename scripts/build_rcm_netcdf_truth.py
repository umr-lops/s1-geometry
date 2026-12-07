"""Build a subsampled per-pixel ground-truth table from RCM L1 netCDF products.

Each input is an xsar-style RCM dataset (variables ``incidence``, ``elevation``, ``offboresight``,
``longitude``, ``latitude`` on a (line, sample) grid, ``sample`` being the range axis).  The
output has one row per kept grid node, joined to the catalogue so the calibration can group by
beam, satellite and pass.

The datasets carry no heading variable.  ``heading_line`` is the azimuth of the direction of
increasing ``line`` in a local km frame; ``heading_flight`` is that azimuth made consistent with the
catalogue ``orbitDirection`` (northbound pass -> north component > 0), because ``lines_flipped``
means the line axis is not guaranteed to run along the flight.  ``heading_ok`` records whether that
flip was needed, so a systematic flip is visible instead of hidden.

Needs xarray (not a dependency of the package).

Usage:
    python scripts/build_rcm_netcdf_truth.py OUT.parquet FILE.nc [FILE.nc ...]
        [--audit data/rcm_catalogue_audit.parquet] [--step 4]
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

KM_PER_DEG = 2.0 * np.pi * 6371.0 / 360.0
NEEDED = ["incidence", "elevation", "offboresight", "longitude", "latitude"]


def parse_safe(name: str) -> dict:
    """Satellite and beam from a product name ``RCM2_OK..._PK..._1_SC50MA_YYYYMMDD_..._GRD``."""
    tokens = name.split("_")
    if len(tokens) < 6 or not tokens[0].startswith("RCM"):
        raise ValueError(f"not an RCM product name: {name!r}")
    return {"satelliteId": f"RCM-{tokens[0][3:]}", "beamMnemonic": tokens[4]}


def line_heading_deg(lon: np.ndarray, lat: np.ndarray) -> np.ndarray:
    """Azimuth (deg, clockwise from north) of increasing ``line``, with longitude wrapped."""
    dlon = np.diff(lon, axis=0)
    dlon = (dlon + 180.0) % 360.0 - 180.0
    dlat = np.diff(lat, axis=0)
    lat_mid = 0.5 * (lat[1:] + lat[:-1])
    east = dlon * KM_PER_DEG * np.cos(np.radians(lat_mid))
    north = dlat * KM_PER_DEG
    heading = np.degrees(np.arctan2(east, north)) % 360.0
    # forward difference: repeat the last row so the shape matches the grid
    return np.vstack([heading, heading[-1:]])


def product_table(path: Path, step: int, audit: pd.DataFrame | None) -> pd.DataFrame:
    with xr.open_dataset(path) as ds:
        missing = [v for v in NEEDED if v not in ds]
        if missing:
            raise ValueError(f"{path.name}: missing variables {missing}")
        safe = ds.attrs["safe"]
        lines_flipped = bool(ds["lines_flipped"].values) if "lines_flipped" in ds else None
        samples_flipped = bool(ds["samples_flipped"].values) if "samples_flipped" in ds else None
        grids = {v: ds[v].values.astype(float) for v in NEEDED}
        lines = ds["line"].values
        samples = ds["sample"].values
        footprint = ds.attrs.get("footprint")
    info = parse_safe(safe)
    orbit = None
    if audit is not None:
        hit = audit[audit["title"] == safe]
        if len(hit):
            orbit = hit.iloc[0]["orbitDirection"]
            info.update({k: hit.iloc[0][k] for k in ("beamMnemonic", "satelliteId")})
    heading = line_heading_deg(grids["longitude"], grids["latitude"])
    sel = (slice(0, None, step), slice(0, None, step))
    li, si = np.meshgrid(
        np.arange(len(lines))[sel[0]], np.arange(len(samples))[sel[1]], indexing="ij"
    )
    table = pd.DataFrame(
        {
            "line": lines[li.ravel()],
            "sample": samples[si.ravel()],
            "lon": grids["longitude"][sel].ravel(),
            "lat": grids["latitude"][sel].ravel(),
            "incidence": grids["incidence"][sel].ravel(),
            "elevation": grids["elevation"][sel].ravel(),
            "offboresight": grids["offboresight"][sel].ravel(),
            "heading_line": heading[sel].ravel(),
        }
    )
    table = table[np.isfinite(table[["lon", "lat", "incidence", "elevation"]]).all(axis=1)]
    table["title"] = safe
    table["footprint_wkt"] = footprint
    table["orbitDirection"] = orbit
    table["lines_flipped"] = lines_flipped
    table["samples_flipped"] = samples_flipped
    for key, value in info.items():
        table[key] = value
    # Flight heading consistent with the catalogue pass direction (see module docstring).
    flip = np.zeros(len(table), dtype=bool)
    if orbit in ("Ascending", "Descending"):
        north = np.cos(np.radians(table["heading_line"].to_numpy()))
        flip = (north < 0) if orbit == "Ascending" else (north > 0)
    table["heading_flight"] = (table["heading_line"].to_numpy() + 180.0 * flip) % 360.0
    table["heading_flipped"] = flip
    return table.reset_index(drop=True)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("out", type=Path)
    parser.add_argument("files", nargs="+", type=Path)
    parser.add_argument(
        "--audit",
        type=Path,
        default=None,
        help="catalogue audit parquet (scripts/audit_rcm_catalogue.py) for orbitDirection",
    )
    parser.add_argument("--step", type=int, default=4, help="keep every STEP-th grid node")
    args = parser.parse_args()

    audit = pd.read_parquet(args.audit) if args.audit else None
    parts = []
    for path in args.files:
        try:
            parts.append(product_table(path, args.step, audit))
        except (ValueError, KeyError) as error:
            print(f"skipped {path.name}: {error}", file=sys.stderr)
    if not parts:
        return 1
    table = pd.concat(parts, ignore_index=True)
    table.to_parquet(args.out)
    print(f"{len(parts)} products, {len(table)} nodes -> {args.out}")
    summary = table.groupby(["title", "beamMnemonic"]).agg(
        n=("incidence", "size"),
        inc_min=("incidence", "min"),
        inc_max=("incidence", "max"),
        ele_min=("elevation", "min"),
        ele_max=("elevation", "max"),
        flipped=("heading_flipped", "mean"),
    )
    print(summary.round(2).to_string())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
