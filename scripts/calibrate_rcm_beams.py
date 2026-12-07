"""Fit the per-beam incidence / elevation profiles of ``dfrac`` from the ground-truth table.

Input is the table of ``scripts/build_rcm_l1_truth.py`` (per-pixel incidence / elevation / lon / lat
with the product title).  For each product the catalogue polygon and ``orbitDirection`` are read
back from the EODMS daily parquet, ``dfrac`` of every node is computed with
``s1_geometry.rcm`` (so the fit sees exactly what production sees), and a polynomial per beam
is fitted on the pooled products of that beam.

What is reported per beam, and what it does not tell you:

* ``rmse_*``           residual on the fitting data (in-sample).
* ``holdout_rmse_*``   fit on the first half of each product's lines, scored on the second half:
                       along-track stability within a product.  It is NOT a test on another
                       product, satellite or latitude.
* ``lopo_*``           leave-one-product-out, for beams with at least ``--min-lopo`` products: each
                       product is scored by a fit that never saw it.  This is the cross-product
                       error.  ``lopo_p95_product_rmse_*`` is the 95th percentile over products of
                       the per-product RMSE, i.e. what a typical bad product looks like;
                       ``lopo_bias_by_satellite_*`` shows whether one satellite sits off the others.
* ``edge_spread_*``    std of the per-product fitted near/far incidence (two or more products).

Usage:
    python scripts/calibrate_rcm_beams.py TRUTH.parquet OUT.json [--catalogue-dir DIR] [--degree 3]
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from s1_geometry.rcm import rcm_footprint  # noqa: E402

CATALOGUE_DIR = Path(
    "/scale/project/lops-siam-sentinel1-workbench/data/ifremer/"
    "metadata_eodms_rcm/daily_parquet_files"
)


def catalogue_row(title: str, directory: Path) -> pd.Series:
    stamp = title.split("_")[5]  # RCM2_OK..._PK..._1_SC50MA_YYYYMMDD_HHMMSS_...
    day = f"{stamp[:4]}-{stamp[4:6]}-{stamp[6:8]}"
    frame = pd.read_parquet(
        directory / f"rcm_{day}.parquet",
        columns=["title", "geometry", "orbitDirection", "beamMnemonic"],
    )
    hit = frame[frame["title"] == title]
    if hit.empty:
        raise LookupError(f"{title} not in the catalogue for {day}")
    return hit.iloc[0]


def rmse(x: np.ndarray) -> float:
    return float(np.sqrt(np.mean(np.square(x))))


def lopo(items: list[dict], key: str, degree: int) -> dict:
    """Leave-one-product-out residuals of ``key`` ('inc' or 'ele') for one beam."""
    per_product, by_sat, resid_rows = [], {}, []
    for k, held in enumerate(items):
        rest = [i for j, i in enumerate(items) if j != k]
        coef = np.polyfit(
            np.concatenate([i["x"] for i in rest]), np.concatenate([i[key] for i in rest]), degree
        )
        resid = held[key] - np.polyval(coef, held["x"])
        per_product.append(rmse(resid))
        resid_rows.append(
            pd.DataFrame(
                {
                    "title": held["title"],
                    "satellite": held["satellite"],
                    "lat": held["lat"],
                    "dfrac": held["x"],
                    "resid": resid,
                }
            )
        )
        by_sat.setdefault(held["satellite"], []).append(float(resid.mean()))
    per_product = np.array(per_product)
    return {
        "rmse": float(np.sqrt(np.mean(per_product**2))),
        "p95_product_rmse": float(np.quantile(per_product, 0.95)),
        "max_product_rmse": float(per_product.max()),
        "bias_by_satellite": {s: float(np.mean(v)) for s, v in sorted(by_sat.items())},
        "_residuals": pd.concat(resid_rows, ignore_index=True),
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("truth", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--catalogue-dir", type=Path, default=CATALOGUE_DIR)
    parser.add_argument("--degree", type=int, default=3)
    parser.add_argument(
        "--dump-residuals",
        type=Path,
        default=None,
        help="write the leave-one-product-out residuals of every node to this parquet",
    )
    parser.add_argument(
        "--min-lopo",
        type=int,
        default=5,
        help="leave-one-product-out only for beams with at least this many products",
    )
    args = parser.parse_args()

    truth = pd.read_parquet(args.truth)
    per_beam: dict[str, list[dict]] = {}
    for title, g in truth.groupby("title"):
        try:
            row = catalogue_row(title, args.catalogue_dir)
            fp = rcm_footprint(row["geometry"], row["orbitDirection"])
        except (LookupError, ValueError, FileNotFoundError) as error:
            print(f"skipped {title}: {error}", file=sys.stderr)
            continue
        dfrac = fp.dfrac(g["lon"].to_numpy(), g["lat"].to_numpy())
        keep = (dfrac > -0.02) & (dfrac < 1.02)
        g = g[keep]
        dfrac = np.clip(dfrac[keep], 0.0, 1.0)
        first_half = g["line"].to_numpy() <= np.median(g["line"].to_numpy())
        per_beam.setdefault(row["beamMnemonic"], []).append(
            {
                "title": title,
                "satellite": g["satelliteId"].iloc[0],
                "x": dfrac,
                "inc": g["incidence"].to_numpy(),
                "ele": g["elevation"].to_numpy(),
                "lat": g["lat"].to_numpy(),
                "first": first_half,
            }
        )

    beams: dict[str, dict] = {}
    dumps: list[pd.DataFrame] = []
    for beam, items in sorted(per_beam.items()):
        x = np.concatenate([i["x"] for i in items])
        inc = np.concatenate([i["inc"] for i in items])
        ele = np.concatenate([i["ele"] for i in items])
        lat = np.concatenate([i["lat"] for i in items])
        first = np.concatenate([i["first"] for i in items])
        c_inc = np.polyfit(x, inc, args.degree)
        c_ele = np.polyfit(x, ele, args.degree)
        h_inc = np.polyfit(x[first], inc[first], args.degree)
        h_ele = np.polyfit(x[first], ele[first], args.degree)
        entry = {
            "incidence": c_inc.tolist(),
            "elevation": c_ele.tolist(),
            "rmse_incidence": rmse(inc - np.polyval(c_inc, x)),
            "rmse_elevation": rmse(ele - np.polyval(c_ele, x)),
            "holdout_rmse_incidence": rmse(inc[~first] - np.polyval(h_inc, x[~first])),
            "holdout_rmse_elevation": rmse(ele[~first] - np.polyval(h_ele, x[~first])),
            "n_products": len(items),
            "n_nodes": int(len(x)),
            "satellites": sorted({i["satellite"] for i in items}),
            "lat_range": [float(lat.min()), float(lat.max())],
            "products": [i["title"] for i in items],
        }
        if len(items) >= args.min_lopo:
            for tag, key in (("incidence", "inc"), ("elevation", "ele")):
                result = lopo(items, key, args.degree)
                dumps.append(result.pop("_residuals").assign(beam=beam, quantity=tag))
                for name, value in result.items():
                    entry[f"lopo_{name}_{tag}"] = value
        if len(items) >= 2:
            ends = np.array(
                [
                    [np.polyval(np.polyfit(i["x"], i["inc"], args.degree), v) for v in (0.0, 1.0)]
                    for i in items
                ]
            )
            entry["edge_spread_incidence"] = ends.std(axis=0, ddof=1).tolist()
        beams[beam] = entry
        e = entry
        line = (
            f"{beam}: {len(items)} product(s), {len(x)} nodes, "
            f"lat {lat.min():.1f}..{lat.max():.1f}, "
            f"incidence RMSE {e['rmse_incidence']:.3f} (holdout lines "
            f"{e['holdout_rmse_incidence']:.3f}), "
            f"elevation RMSE {e['rmse_elevation']:.3f} (holdout {e['holdout_rmse_elevation']:.3f})"
        )
        if "lopo_rmse_incidence" in e:
            line += (
                f" | LOPO incidence {e['lopo_rmse_incidence']:.3f} "
                f"(p95 product {e['lopo_p95_product_rmse_incidence']:.3f}), "
                f"elevation {e['lopo_rmse_elevation']:.3f}"
            )
        print(line)
    if not beams:
        return 1
    args.out.parent.mkdir(parents=True, exist_ok=True)
    payload = {"version": 1, "degree": args.degree, "beams": beams}
    args.out.write_text(json.dumps(payload, indent=1) + "\n")  # newline: end-of-file-fixer
    print(f"-> {args.out}")
    if args.dump_residuals and dumps:
        pd.concat(dumps, ignore_index=True).to_parquet(args.dump_residuals)
        print(f"-> {args.dump_residuals}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
