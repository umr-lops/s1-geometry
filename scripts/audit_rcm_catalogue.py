"""Audit the EODMS RCM daily catalogue before fitting anything.

Settles the assumptions the RCM geometry model relies on: footprint shape and vertex order,
look orientation, orbit direction coverage, nominal incidence per beam, antimeridian rings.

Usage:
    python scripts/audit_rcm_catalogue.py [DATA_DIR] [OUT_PARQUET] [--workers N]

Reads only the columns it needs, in threads (the archive is latency bound), and writes one row per
product with the footprint statistics so later steps do not re-read 2700 files.
"""

from __future__ import annotations

import argparse
import struct
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

DATA_DIR = Path(
    "/scale/project/lops-siam-sentinel1-workbench/data/ifremer/"
    "metadata_eodms_rcm/daily_parquet_files"
)
COLUMNS = [
    "recordId",
    "title",
    "satelliteId",
    "productType",
    "beamMnemonic",
    "beamModeType",
    "lookOrientation",
    "orbitDirection",
    "incidenceAngle",
    "acquisitionStartDate",
    "acquisitionEndDate",
    "geometry",
]
KM_PER_DEG = 2.0 * np.pi * 6371.0 / 360.0


def read_wkb_polygon(blob: bytes) -> np.ndarray | None:
    """Exterior ring of a 2D WKB polygon as an (n, 2) lon/lat array, or None if not one."""
    if not blob or len(blob) < 13:
        return None
    order = "<" if blob[0] == 1 else ">"
    kind, rings = struct.unpack(order + "II", blob[1:9])
    if kind != 3 or rings < 1:
        return None
    n = struct.unpack(order + "I", blob[9:13])[0]
    if len(blob) < 13 + 16 * n:
        return None
    return np.array(struct.unpack(order + f"{2 * n}d", blob[13 : 13 + 16 * n])).reshape(n, 2)


def ring_stats(ring: np.ndarray | None) -> dict:
    """Shape statistics of a footprint ring, in a local km frame centred on the ring."""
    empty = dict(
        n_vertices=0,
        closed=False,
        orientation=0,
        crosses_dateline=False,
        lat_mean=np.nan,
        edge_min_km=np.nan,
        edge_max_km=np.nan,
        short_edge_km=np.nan,
        long_edge_km=np.nan,
    )
    if ring is None or len(ring) < 4:
        return empty
    lon = ring[:, 0]
    # A ring that jumps by more than 180 deg between neighbours crosses the dateline.
    crosses = bool(np.abs(np.diff(lon)).max() > 180.0)
    if crosses:
        lon = np.where(lon < 0, lon + 360.0, lon)
    lat = ring[:, 1]
    lat0 = float(lat[:-1].mean())
    xy = np.column_stack(
        [(lon - lon[:-1].mean()) * KM_PER_DEG * np.cos(np.radians(lat0)), (lat - lat0) * KM_PER_DEG]
    )
    closed = bool(np.allclose(ring[0], ring[-1]))
    pts = xy[:-1] if closed else xy
    edges = np.linalg.norm(np.diff(np.vstack([pts, pts[:1]]), axis=0), axis=1)
    area2 = float(np.sum(pts[:, 0] * np.roll(pts[:, 1], -1) - np.roll(pts[:, 0], -1) * pts[:, 1]))
    out = dict(
        n_vertices=len(pts),
        closed=closed,
        orientation=int(np.sign(area2)),
        crosses_dateline=crosses,
        lat_mean=lat0,
        edge_min_km=float(edges.min()),
        edge_max_km=float(edges.max()),
    )
    if len(pts) == 4:
        out["short_edge_km"] = 0.5 * min(edges[0] + edges[2], edges[1] + edges[3])
        out["long_edge_km"] = 0.5 * max(edges[0] + edges[2], edges[1] + edges[3])
    else:
        out["short_edge_km"] = out["long_edge_km"] = np.nan
    return out


def load_day(path: Path) -> pd.DataFrame:
    available = set(pq.ParquetFile(path).schema_arrow.names)
    frame = pq.read_table(path, columns=[c for c in COLUMNS if c in available]).to_pandas()
    stats = pd.DataFrame(
        [ring_stats(read_wkb_polygon(b)) for b in frame["geometry"]], index=frame.index
    )
    out = pd.concat([frame.drop(columns="geometry"), stats], axis=1)
    out["file"] = path.name
    return out


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("data_dir", nargs="?", type=Path, default=DATA_DIR)
    parser.add_argument("out", nargs="?", type=Path, default=Path("rcm_catalogue_audit.parquet"))
    parser.add_argument("--workers", type=int, default=16)
    args = parser.parse_args()

    files = sorted(args.data_dir.glob("rcm_*.parquet"))
    if not files:
        print(f"no rcm_*.parquet under {args.data_dir}", file=sys.stderr)
        return 1
    failed: list[tuple[str, str]] = []

    def safe(path: Path) -> pd.DataFrame | None:
        try:
            return load_day(path)
        except Exception as error:  # report, do not hide: a missing day changes the audit
            failed.append((path.name, f"{type(error).__name__}: {error}"))
            return None

    with ThreadPoolExecutor(args.workers) as pool:
        parts = [p for p in pool.map(safe, files) if p is not None and len(p)]
    df = pd.concat(parts, ignore_index=True)
    df.to_parquet(args.out)

    print(
        f"{len(files)} files ({len(failed)} failed), {len(df)} products "
        f"{df.acquisitionStartDate.min():%Y-%m-%d} .. {df.acquisitionStartDate.max():%Y-%m-%d}"
    )
    for name, why in failed[:10]:
        print(f"  FAILED {name}: {why}")
    for col in ("satelliteId", "productType", "lookOrientation", "orbitDirection"):
        print(f"\n{col}:\n{df[col].value_counts(dropna=False).to_string()}")
    print(
        "\nfootprint vertices:",
        df.n_vertices.value_counts().to_dict(),
        "| closed:",
        df.closed.value_counts().to_dict(),
        "| orientation (+1 ccw):",
        df.orientation.value_counts().to_dict(),
        "| crosses dateline:",
        int(df.crosses_dateline.sum()),
    )
    beam = df.groupby("beamMnemonic").agg(
        n=("recordId", "size"),
        mode=("beamModeType", "first"),
        nominal_inc=("incidenceAngle", lambda s: sorted(s.dropna().unique().tolist())),
        sats=("satelliteId", lambda s: sorted(s.unique().tolist())),
        short_km=("short_edge_km", "median"),
        long_km=("long_edge_km", "median"),
    )
    print("\nper beam (median edge lengths in km):")
    print(beam.sort_values("n", ascending=False).round(0).to_string())
    mixed = beam[beam.nominal_inc.map(len) > 1]
    print(f"\nbeams with more than one nominal incidence: {len(mixed)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
