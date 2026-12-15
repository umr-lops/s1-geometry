"""Build ground truth from the RADARSAT-2 L1 archive annotations (no imagery is read).

For each product of the inventory, ``product.xml`` (~90 KB) gives the geolocation grid, the
satellite state vectors, the antenna pointing and the beam.  A (lines x pixels) sample of the
swath is written with, per node, the geometric ``incidence`` and ``elevation`` (satellite
position at the zero-Doppler time of the node, WGS84) and the catalogue footprint the product
belongs to, so the
calibration needs nothing but this table.

The catalogue does not list L1 products: it lists RAW segments, titled ``rsat2_<date>_<position>``,
of about 75 s each, grouped in a data take by ``imageId``.  The L1 product carries the same
``imageId``; the segment is the one of that data take with the largest overlap in time.  Products
without such a segment are reported and skipped (calibration sees the production polygon).

Two products-level checks are written beside the nodes, because each guards a convention that is
easy to get wrong silently:

* ``zd_vs_line_s``: the largest gap between the zero-Doppler time of a node and the time the
  line-time convention gives it (a wrong ``lineTimeOrdering`` would show here);
* ``inc_*_geo`` / ``inc_*_xml``: the geometric incidence at the two edges against the product's own
  ``incidenceAngleNearRange`` / ``FarRange``.

Usage:
    python scripts/build_rs2_l1_truth.py OUT_NODES.parquet OUT_PRODUCTS.parquet
        [--inventory rs2_l1_products.txt] [--workers 16] [--pixels 41] [--lines 0.1,0.5,0.9]
"""

from __future__ import annotations

import argparse
import sys
import threading
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from audit_rcm_catalogue import read_wkb_polygon
from rs2_l1 import geometric_angles, read_annotation, to_ecef

CATALOGUE_DIR = Path(
    "/scale/project/lops-siam-sentinel1-workbench/data/ifremer/"
    "metadata_eodms_rs2/daily_parquet_files"
)
CAT_COLUMNS = [
    "title",
    "imageId",
    "position",
    "beamMode",
    "polarization",
    "lookOrientation",
    "orbitDirection",
    "incidenceAngle",
    "acquisitionStartDate",
    "acquisitionEndDate",
    "geometry",
]
KM_PER_DEG = 2.0 * np.pi * 6371.0 / 360.0
_cache: dict[str, pd.DataFrame] = {}
_lock = threading.Lock()


def catalogue_day(day: str, directory: Path) -> pd.DataFrame:
    with _lock:
        if day not in _cache:
            path = directory / f"rs2_{day}.parquet"
            if path.exists():
                avail = set(pq.ParquetFile(path).schema_arrow.names)
                frame = pq.read_table(path, columns=[c for c in CAT_COLUMNS if c in avail])
                _cache[day] = frame.to_pandas()
            else:
                _cache[day] = pd.DataFrame(columns=CAT_COLUMNS)
        return _cache[day]


def match_segment(ann, directory: Path):
    """The catalogue row of the product's data take that overlaps it most, with the overlap."""
    t0 = min(ann.first_line_time, ann.last_line_time)
    t1 = max(ann.first_line_time, ann.last_line_time)
    day = t0.astype("datetime64[D]")
    frames = [catalogue_day(str(day + np.timedelta64(k, "D")), directory) for k in (-1, 0, 1)]
    cat = pd.concat(frames, ignore_index=True)
    cat = cat[cat["imageId"].astype(str) == str(ann.image_id)]
    best, best_overlap = None, 0.0
    for row in cat.itertuples():
        s = np.datetime64(row.acquisitionStartDate.tz_convert(None), "ns")
        e = np.datetime64(row.acquisitionEndDate.tz_convert(None), "ns")
        overlap = (min(e, t1) - max(s, t0)).astype("timedelta64[ns]").astype(float) * 1e-9
        if overlap > best_overlap:
            best, best_overlap = row, overlap
    duration = (t1 - t0).astype("timedelta64[ns]").astype(float) * 1e-9
    return best, best_overlap / max(duration, 1e-9), len(cat)


def ring_contains(ring: np.ndarray, lon, lat, tol_km: float = 2.0) -> np.ndarray:
    """Whether points lie inside a (convex) 4-corner ring, boundary and ``tol_km`` included."""
    lon0 = float(ring[:4, 0][0])
    unwrap = lambda x: (np.asarray(x, float) - lon0 + 180.0) % 360.0 - 180.0  # noqa: E731
    lat0 = float(ring[:4, 1].mean())
    k = np.cos(np.radians(lat0))
    c = np.column_stack([unwrap(ring[:4, 0]) * KM_PER_DEG * k, (ring[:4, 1] - lat0) * KM_PER_DEG])
    p = np.column_stack([unwrap(lon) * KM_PER_DEG * k, (np.asarray(lat) - lat0) * KM_PER_DEG])
    nxt = np.roll(c, -1, axis=0)
    sign = np.sign(np.sum(c[:, 0] * nxt[:, 1] - nxt[:, 0] * c[:, 1]))
    inside = np.ones(len(p), dtype=bool)
    for i in range(4):
        edge = c[(i + 1) % 4] - c[i]
        dist = (edge[0] * (p[:, 1] - c[i][1]) - edge[1] * (p[:, 0] - c[i][0])) / np.linalg.norm(
            edge
        )
        inside &= sign * dist >= -tol_km
    return inside


def product_rows(path: str, catalogue: Path, line_fracs, n_pix: int):
    """(node rows, product row) for one product, or (None, reason)."""
    name = Path(path).name
    try:
        ann = read_annotation(Path(path) / "product.xml")
    except (OSError, ValueError, KeyError, StopIteration) as error:
        return None, f"{name}: {type(error).__name__}: {error}"

    pixels = np.linspace(0.0, ann.n_pixels - 1.0, n_pix)
    frames, zd_gap = [], 0.0
    for frac in line_fracs:
        line = np.full(n_pix, frac * (ann.n_lines - 1.0))
        lon, lat = ann.geolocate(line, pixels)
        target = to_ecef(lon, lat)
        t_zd = ann.zero_doppler_time(target)
        gap = (t_zd - ann.line_time(line)).astype("timedelta64[ns]").astype(float) * 1e-9
        zd_gap = max(zd_gap, float(np.abs(gap).max()))
        sat, _ = ann.satellite_state(t_zd)
        geo = geometric_angles(sat, lon, lat)
        frames.append(
            pd.DataFrame(
                {
                    "line": line,
                    "sample": pixels,
                    "lon": lon,
                    "lat": lat,
                    "incidence": geo["incidence"],
                    "elevation": geo["elevation_geodetic"],
                    "elevation_geocentric": geo["elevation_geocentric"],
                    "slant_range": geo["slant_range"],
                    "sat_height": geo["sat_height"],
                    "title": name,
                }
            )
        )
    nodes = pd.concat(frames, ignore_index=True)
    mid = nodes[nodes["line"] == nodes["line"].unique()[len(line_fracs) // 2]].sort_values("sample")
    inc_first, inc_last = float(mid["incidence"].iloc[0]), float(mid["incidence"].iloc[-1])

    seg, overlap, n_take = match_segment(ann, catalogue)
    product = {
        "title": name,
        "beam": ann.beam,
        "acquisition_type": ann.acquisition_type,
        "pass_direction": ann.pass_direction,
        "antenna_pointing": ann.antenna_pointing,
        "image_id": ann.image_id,
        "product_type": ann.product_type,
        "polarizations": ann.polarizations,
        "line_time_ordering": ann.line_time_ordering,
        "pixel_time_ordering": ann.pixel_time_ordering,
        "t_first": ann.first_line_time,
        "t_last": ann.last_line_time,
        "n_lines": ann.n_lines,
        "n_pixels": ann.n_pixels,
        "pixel_spacing_m": ann.pixel_spacing_m,
        "lat_mean": float(nodes["lat"].mean()),
        "tie_height_max": float(np.abs(ann.tie_height).max()),
        "zd_vs_line_s": zd_gap,
        "inc_near_xml": ann.incidence_near_deg,
        "inc_far_xml": ann.incidence_far_deg,
        "inc_first_pixel_geo": inc_first,
        "inc_last_pixel_geo": inc_last,
        "sat_height_xml_km": ann.satellite_height_m / 1e3,
        "sat_height_geo_km": float(nodes["sat_height"].mean()) / 1e3,
        "n_catalogue_in_take": n_take,
        "overlap": overlap,
        "matched": seg is not None,
    }
    if seg is not None:
        ring = read_wkb_polygon(seg.geometry)
        inside = ring_contains(ring, nodes["lon"].to_numpy(), nodes["lat"].to_numpy())
        product.update(
            {
                "catalogue_title": seg.title,
                "catalogue_position": seg.position,
                "catalogue_beam_mode": seg.beamMode,
                "catalogue_look": seg.lookOrientation,
                "catalogue_orbit": seg.orbitDirection,
                "catalogue_incidence": float(seg.incidenceAngle),
                "catalogue_polarization": seg.polarization,
                "ring_cover": float(inside.mean()),
                **{f"ring_lon{i}": float(ring[i, 0]) for i in range(4)},
                **{f"ring_lat{i}": float(ring[i, 1]) for i in range(4)},
            }
        )
    return nodes, product


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("nodes", type=Path)
    parser.add_argument("products", type=Path)
    parser.add_argument("--inventory", type=Path, default=Path("rs2_l1_products.txt"))
    parser.add_argument("--catalogue-dir", type=Path, default=CATALOGUE_DIR)
    parser.add_argument("--workers", type=int, default=16)
    parser.add_argument("--lines", default="0.1,0.5,0.9", help="scene fractions along track")
    parser.add_argument("--pixels", type=int, default=41)
    args = parser.parse_args()

    paths = sorted(set(args.inventory.read_text().split()))
    fracs = [float(x) for x in args.lines.split(",")]
    print(f"{len(paths)} products", flush=True)
    with ThreadPoolExecutor(args.workers) as pool:
        results = list(
            pool.map(lambda p: product_rows(p, args.catalogue_dir, fracs, args.pixels), paths)
        )
    skipped = [r[1] for r in results if r[0] is None]
    for message in skipped[:15]:
        print("skipped", message, file=sys.stderr)
    products = pd.DataFrame([r[1] for r in results if r[0] is not None])
    nodes = pd.concat([r[0] for r in results if r[0] is not None], ignore_index=True)
    nodes.to_parquet(args.nodes)
    products.to_parquet(args.products)
    print(
        f"{len(products)} products ({len(skipped)} unreadable), "
        f"{int(products['matched'].sum())} matched to a catalogue segment, {len(nodes)} nodes"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
