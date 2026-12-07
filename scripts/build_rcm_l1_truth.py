"""Build ground truth from the RCM L1 archive annotations (no imagery is read).

For each selected product, ``metadata/product.xml`` and ``metadata/calibration/incidenceAngles.xml``
(~1.5 MB together) give the incidence table, the geolocation grid and the satellite state vectors.
A (lines x pixels) sample of the swath is written in the schema ``calibrate_rcm_beams.py`` reads:
per-node
``incidence`` / ``elevation`` / ``lon`` / ``lat`` with the product ``title``, so
it can be fed to it unchanged.

``incidence`` is the product's own incidence table.  ``elevation`` is geometric (satellite position
to ground point); the nadir convention is a choice, so both are kept (``elevation_geocentric`` /
``elevation_geodetic``) and ``--elevation`` picks the one copied to ``elevation``.  Check it against
an independent truth (products that also have an xsar netCDF) before trusting it.

Usage:
    python scripts/build_rcm_l1_truth.py OUT.parquet [--inventory rcm_l1_products.txt]
        [--beams SC50MA,SCLNA] [--max-per-beam 200] [--workers 16] [--elevation geodetic]
"""

from __future__ import annotations

import argparse
import sys
import threading
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from rcm_l1 import geometric_angles, read_annotation  # noqa: E402

L1_ROOT = Path("/legacy/project/cersat/public/provider/csa/satellite/l1/rcm")
CATALOGUE_DIR = Path(
    "/scale/project/lops-siam-sentinel1-workbench/data/ifremer/"
    "metadata_eodms_rcm/daily_parquet_files"
)
_cache: dict[str, set[str]] = {}
_lock = threading.Lock()


def in_catalogue(title: str, directory: Path) -> bool:
    """Whether the product is in the EODMS catalogue (calibration sees the production polygon)."""
    stamp = title.split("_")[5]
    day = f"{stamp[:4]}-{stamp[4:6]}-{stamp[6:8]}"
    with _lock:
        if day not in _cache:
            path = directory / f"rcm_{day}.parquet"
            _cache[day] = (
                set(pd.read_parquet(path, columns=["title"])["title"]) if path.exists() else set()
            )
        return title in _cache[day]


def select(inventory: Path, beams: set[str] | None, cap: int) -> list[str]:
    """GRD products from the inventory, de-duplicated, at most ``cap`` per beam, spread evenly."""
    chosen: dict[str, str] = {}
    for line in inventory.read_text().splitlines():
        parts = line.strip().split("/")
        if len(parts) != 5 or not parts[4].endswith("_GRD"):
            continue
        # '2026_save' directories duplicate products: keep the regular year directory
        if parts[4] not in chosen or "save" in chosen[parts[4]]:
            chosen[parts[4]] = line.strip()
    by_beam: dict[str, list[str]] = {}
    for path in (chosen[name] for name in sorted(chosen)):
        beam = path.split("/")[1].upper()
        if beams is None or beam in beams:
            by_beam.setdefault(beam, []).append(path)
    out: list[str] = []
    for paths in by_beam.values():
        paths.sort(key=lambda p: (p.split("/")[0], p.split("/")[4]))  # satellite, then name (time)
        step = max(len(paths) / cap, 1.0)
        out += [paths[int(i * step)] for i in range(min(cap, len(paths)))]
    return out


def product_rows(
    path: str, root: Path, catalogue: Path, line_fracs, n_pix: int
) -> list[dict] | str:
    """Rows for one product, or a string saying why it was skipped."""
    title = path.split("/")[-1]
    try:
        if not in_catalogue(title, catalogue):
            return f"{title}: not in the catalogue"
        ann = read_annotation(root / path / "metadata" / "product.xml")
    except (OSError, ValueError, KeyError, StopIteration) as error:
        return f"{title}: {type(error).__name__}: {error}"
    pixels = np.linspace(0.0, ann.n_pixels - 1.0, n_pix)
    rows = []
    for frac in line_fracs:
        line = np.full(n_pix, frac * (ann.n_lines - 1.0))
        lon, lat = ann.geolocate(line, pixels)
        geo = geometric_angles(ann.satellite_ecef(ann.line_time(line)), lon, lat)
        table = ann.incidence_table(pixels)
        rows.append(
            pd.DataFrame(
                {
                    "line": line,
                    "sample": pixels,
                    "lon": lon,
                    "lat": lat,
                    "incidence": table,
                    "incidence_geometric": geo["incidence"],
                    "elevation_geocentric": geo["elevation_geocentric"],
                    "elevation_geodetic": geo["elevation_geodetic"],
                    "title": title,
                    "satelliteId": ann.satellite,
                    "beamMnemonic": ann.beam,
                    "orbitDirection": ann.pass_direction,
                    "antennaPointing": ann.antenna_pointing,
                }
            )
        )
    return pd.concat(rows, ignore_index=True)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("out", type=Path)
    parser.add_argument("--inventory", type=Path, default=Path("rcm_l1_products.txt"))
    parser.add_argument("--root", type=Path, default=L1_ROOT)
    parser.add_argument("--catalogue-dir", type=Path, default=CATALOGUE_DIR)
    parser.add_argument(
        "--beams", default=None, help="comma-separated beam mnemonics (default: all)"
    )
    parser.add_argument("--max-per-beam", type=int, default=200)
    parser.add_argument("--workers", type=int, default=16)
    parser.add_argument("--lines", default="0.1,0.5,0.9", help="scene fractions along track")
    parser.add_argument("--pixels", type=int, default=41)
    parser.add_argument("--elevation", choices=("geocentric", "geodetic"), default="geodetic")
    args = parser.parse_args()

    beams = {b.strip().upper() for b in args.beams.split(",")} if args.beams else None
    paths = select(args.inventory, beams, args.max_per_beam)
    fracs = [float(x) for x in args.lines.split(",")]
    print(f"{len(paths)} products selected", flush=True)
    with ThreadPoolExecutor(args.workers) as pool:
        results = list(
            pool.map(
                lambda p: product_rows(p, args.root, args.catalogue_dir, fracs, args.pixels), paths
            )
        )
    frames = [r for r in results if isinstance(r, pd.DataFrame)]
    skipped = [r for r in results if isinstance(r, str)]
    for message in skipped[:15]:
        print("skipped", message, file=sys.stderr)
    if not frames:
        return 1
    table = pd.concat(frames, ignore_index=True)
    table["elevation"] = table[f"elevation_{args.elevation}"]
    table.to_parquet(args.out)
    print(f"{len(frames)} products ({len(skipped)} skipped), {len(table)} nodes -> {args.out}")
    per = table.groupby("beamMnemonic").agg(
        products=("title", "nunique"),
        satellites=("satelliteId", "nunique"),
        lat_min=("lat", "min"),
        lat_max=("lat", "max"),
    )
    print(per.sort_values("products", ascending=False).round(1).to_string())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
