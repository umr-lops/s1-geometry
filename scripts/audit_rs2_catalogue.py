"""Audit the EODMS RADARSAT-2 daily catalogue before fitting anything.

Settles the assumptions the RS2 geometry model relies on: footprint shape and vertex order, look
orientation (RADARSAT-2 can look left, RCM never does), orbit direction coverage, the nominal
incidence per beam position, antimeridian rings, and what ``productType`` the catalogue lists.

Usage:
    python scripts/audit_rs2_catalogue.py [DATA_DIR] [OUT_PARQUET] [--workers N]

Reads only the columns it needs, in threads (the archive is latency bound), and writes one row per
catalogue entry with the footprint statistics so later steps do not re-read 6900 files.  The
footprint statistics are the RCM audit's (``audit_rcm_catalogue.ring_stats``).
"""

from __future__ import annotations

import argparse
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd
import pyarrow.parquet as pq
from audit_rcm_catalogue import read_wkb_polygon, ring_stats

DATA_DIR = Path(
    "/scale/project/lops-siam-sentinel1-workbench/data/ifremer/"
    "metadata_eodms_rs2/daily_parquet_files"
)
COLUMNS = [
    "recordId",
    "title",
    "imageId",
    "datasetId",
    "satellite",
    "productType",
    "beamMode",
    "sensorMode",
    "position",
    "polarization",
    "lookOrientation",
    "orbitDirection",
    "absoluteOrbit",
    "incidenceAngle",
    "spatialResolution",
    "acquisitionStartDate",
    "acquisitionEndDate",
    "geometry",
]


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
    parser.add_argument("out", nargs="?", type=Path, default=Path("rs2_catalogue_audit.parquet"))
    parser.add_argument("--workers", type=int, default=16)
    args = parser.parse_args()

    files = sorted(args.data_dir.glob("rs2_*.parquet"))
    if not files:
        print(f"no rs2_*.parquet under {args.data_dir}", file=sys.stderr)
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
        f"{len(files)} files ({len(failed)} failed), {len(df)} entries "
        f"{df.acquisitionStartDate.min():%Y-%m-%d} .. {df.acquisitionStartDate.max():%Y-%m-%d}"
    )
    for name, why in failed[:10]:
        print(f"  FAILED {name}: {why}")
    for col in ("satellite", "productType", "lookOrientation", "orbitDirection"):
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
    beam = df.groupby("position").agg(
        n=("recordId", "size"),
        mode=("beamMode", "first"),
        nominal_inc=("incidenceAngle", lambda s: sorted(s.dropna().unique().tolist())),
        left=("lookOrientation", lambda s: int((s == "Left").sum())),
        short_km=("short_edge_km", "median"),
        long_km=("long_edge_km", "median"),
    )
    print("\nper beam position (median edge lengths in km):")
    print(beam.sort_values("n", ascending=False).round(0).to_string())
    mixed = beam[beam.nominal_inc.map(len) > 1]
    print(f"\npositions with more than one nominal incidence: {len(mixed)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
