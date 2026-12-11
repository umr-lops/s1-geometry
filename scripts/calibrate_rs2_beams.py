"""Calibrate the RS2 beam constants and the orbit-height model on the L1 truth.

Reads the tables written by ``build_rs2_l1_truth.py`` and writes
``src/s1_geometry/data/rs2_beams.json``:

* the orbit-height coefficients (global): the satellite height above the ellipsoid as a harmonic of
  the argument of latitude, fitted to the nodes' satellite heights;
* per beam, the far-edge elevation angle ``eps_far_deg`` (the only free number of the model; see
  :mod:`s1_geometry.rs2`), fitted to the incidence and elevation of that beam's nodes, with the
  in-sample residuals, the leave-one-product-out (LOPO) RMSE and the latitude range of the data.

The swath position (``dfrac``) of every node is computed with the shipped ``rs2_footprint`` from the
catalogue ring of the product, so the calibration sees exactly what production sees.

Usage:
    python scripts/calibrate_rs2_beams.py NODES.parquet PRODUCTS.parquet OUT.json
        [--min-lopo 5] [--dump-residuals RESIDUALS.parquet]
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from s1_geometry.rs2 import (  # noqa: E402
    RS2_ORBIT_INCLINATION_DEG,
    _argument_of_latitude,
    _profile,
    rs2_footprint,
)


def rms(values) -> float:
    return float(np.sqrt(np.mean(np.square(np.asarray(values, dtype=float)))))


def height_features(lat, ascending) -> np.ndarray:
    u = np.where(ascending, _argument_of_latitude(lat, True), _argument_of_latitude(lat, False))
    return np.column_stack([np.ones_like(u), np.cos(u), np.sin(u), np.cos(2 * u), np.sin(2 * u)])


def prepare(nodes: pd.DataFrame, products: pd.DataFrame) -> pd.DataFrame:
    """Nodes with the swath position, width and heading of their product's catalogue ring."""
    products = products[products["matched"]].set_index("title")
    parts, failed = [], 0
    for title, g in nodes[nodes["title"].isin(products.index)].groupby("title"):
        r = products.loc[title]
        ring = np.array([[r[f"ring_lon{i}"], r[f"ring_lat{i}"]] for i in range(4)])
        try:
            fp = rs2_footprint(ring, r["pass_direction"], r["antenna_pointing"])
        except ValueError:
            failed += 1
            continue
        lon, lat = g["lon"].to_numpy(), g["lat"].to_numpy()
        parts.append(
            g.assign(
                dfrac=np.clip(fp.dfrac(lon, lat), 0.0, 1.0),
                delta_xi=fp.delta_xi,
                heading=fp.heading_deg,
                ascending=r["pass_direction"] == "Ascending",
                beam=r["beam"],
            )
        )
    if failed:
        print(f"{failed} footprints failed")
    return pd.concat(parts, ignore_index=True)


def predict(d: pd.DataFrame, eps_far: float, height: np.ndarray):
    return _profile(
        d["dfrac"].to_numpy(),
        d["delta_xi"].to_numpy(),
        d["lat"].to_numpy(),
        d["heading"].to_numpy(),
        height,
        eps_far,
    )


def fit_eps_far(d: pd.DataFrame, height: np.ndarray) -> float:
    """Golden-section search of the far-edge elevation minimising the incidence + elevation SSE."""
    inc, ele = d["incidence"].to_numpy(), d["elevation"].to_numpy()

    def cost(eps: float) -> float:
        i, e = predict(d, eps, height)
        return float(np.mean((i - inc) ** 2) + np.mean((e - ele) ** 2))

    a, b = 15.0, 60.0
    phi = (np.sqrt(5.0) - 1.0) / 2.0
    c, e = b - phi * (b - a), a + phi * (b - a)
    fc, fe = cost(c), cost(e)
    for _ in range(40):
        if fc < fe:
            b, e, fe = e, c, fc
            c = b - phi * (b - a)
            fc = cost(c)
        else:
            a, c, fc = c, e, fe
            e = a + phi * (b - a)
            fe = cost(e)
    return float((a + b) / 2.0)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("nodes", type=Path)
    parser.add_argument("products", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--min-lopo", type=int, default=5, help="products needed for a LOPO score")
    parser.add_argument("--dump-residuals", type=Path, default=None)
    args = parser.parse_args()

    nodes = pd.read_parquet(args.nodes)
    products = pd.read_parquet(args.products)
    d = prepare(nodes, products)
    print(f"{d['title'].nunique()} products, {len(d)} nodes")

    # --- the orbit: satellite height as a harmonic of the argument of latitude
    feats = height_features(d["lat"].to_numpy(), d["ascending"].to_numpy())
    coeffs, *_ = np.linalg.lstsq(feats, d["sat_height"].to_numpy(), rcond=None)
    height = feats @ coeffs
    height_rmse = rms(height - d["sat_height"].to_numpy())
    print(f"height model: rmse {height_rmse / 1e3:.3f} km, coefficients {np.round(coeffs, 1)}")

    # --- the beams
    prod = products.set_index("title")
    beams: dict[str, dict] = {}
    rows = []
    for beam, g in d.groupby("beam"):
        h = height[g.index]
        eps = fit_eps_far(g, h)
        inc, ele = predict(g, eps, h)
        ri, re = inc - g["incidence"].to_numpy(), ele - g["elevation"].to_numpy()
        titles = g["title"].unique()
        sub = prod.loc[titles]
        entry = {
            "eps_far_deg": round(eps, 4),
            "n_products": int(len(titles)),
            "lat_range": [round(float(g["lat"].min()), 2), round(float(g["lat"].max()), 2)],
            "rmse_incidence": round(rms(ri), 4),
            "rmse_elevation": round(rms(re), 4),
            "bias_incidence": round(float(ri.mean()), 4),
            "bias_elevation": round(float(re.mean()), 4),
            "far_incidence_deg": round(float(sub["inc_far_xml"].mean()), 3),
            "catalogue_incidence": float(sub["catalogue_incidence"].median()),
        }
        if len(titles) >= args.min_lopo:
            li, le = [], []
            for t in titles:
                held = g["title"] == t
                e = fit_eps_far(g[~held], h[~held.to_numpy()])
                i2, e2 = predict(g[held], e, h[held.to_numpy()])
                li.append(i2 - g.loc[held, "incidence"].to_numpy())
                le.append(e2 - g.loc[held, "elevation"].to_numpy())
            li, le = np.concatenate(li), np.concatenate(le)
            entry["lopo_rmse_incidence"] = round(rms(li), 4)
            entry["lopo_rmse_elevation"] = round(rms(le), 4)
            if args.dump_residuals:
                rows.append(
                    g[["title", "beam", "lat", "dfrac", "ascending"]].assign(
                        res_incidence=li, res_elevation=le
                    )
                )
        beams[beam] = entry
        print(f"{beam:6s} n={entry['n_products']:4d}  eps_far {eps:.4f}  {entry}")

    out = {
        "version": 1,
        "orbit": {
            "inclination_deg": RS2_ORBIT_INCLINATION_DEG,
            "height_coefficients_m": [round(float(c), 3) for c in coeffs],
            "height_rmse_m": round(height_rmse, 1),
            "n_products": int(d["title"].nunique()),
        },
        "beams": beams,
    }
    args.out.write_text(json.dumps(out, indent=1) + "\n")
    print(f"-> {args.out}")
    if args.dump_residuals and rows:
        pd.concat(rows).to_parquet(args.dump_residuals)
        res = pd.concat(rows)
        res["band"] = pd.cut(res["lat"].abs(), [0, 15, 30, 45, 60])
        print("\nLOPO incidence RMSE by |lat| band:")
        print(res.groupby("band", observed=True)["res_incidence"].agg(rms).round(4).to_string())
        print("LOPO incidence RMSE by pass:")
        print(res.groupby("ascending")["res_incidence"].agg(rms).round(4).to_string())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
