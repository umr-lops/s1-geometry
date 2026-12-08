"""Add the WV (or RCM) angle columns to a table of reference points (pandas).

Typical use: a Parquet of WV imagettes with the product footprint (the CDSE
OData ``Footprint``, one MultiPolygon per product) and a reference point per
row (``ref_lon`` / ``ref_lat``, e.g. the imagette centre)::

    import pandas as pd
    from s1_geometry.table import add_wv_angle_columns

    df = pd.read_parquet("wv_imagettes.parquet")
    df = add_wv_angle_columns(df, footprint="Footprint", lon="ref_lon", lat="ref_lat")
    df.to_parquet("wv_imagettes_with_angles.parquet")

Only metadata is needed: the satellite distance comes from the orbit model of
:mod:`s1_geometry.orbit`.  Requires the optional ``parquet`` extra (pandas).

The RADARSAT Constellation Mission has its own function, :func:`add_rcm_angle_columns`, for an
EODMS catalogue table (``geometry``, ``orbitDirection`` and ``beamMnemonic`` columns)::

    df = pd.read_parquet("rcm_2026-01-19.parquet")
    df = add_rcm_angle_columns(df)                              # at the footprint centre
    df = add_rcm_angle_columns(df, lon="ref_lon", lat="ref_lat")   # or at your own points
"""

from __future__ import annotations

import json

import numpy as np

from s1_geometry.rcm import estimate_rcm_angles, load_rcm_profiles, rcm_footprint
from s1_geometry.wv import estimate_wv_angles

__all__ = ["RCM_COLUMNS", "WV_COLUMNS", "add_rcm_angle_columns", "add_wv_angle_columns"]

#: Names of the columns written by :func:`add_wv_angle_columns`.
WV_COLUMNS = (
    "sar_incidence_angle",
    "sar_elevation_angle",
    "sar_ground_heading",
    "sar_wv_subswath",
)

#: Names of the columns written by :func:`add_rcm_angle_columns`.
RCM_COLUMNS = (
    "sar_incidence_angle",
    "sar_elevation_angle",
    "sar_ground_heading",
    "rcm_product_heading",
    "rcm_heading_offset",
    "rcm_dfrac",
    "rcm_angles_calibrated",
    "rcm_n_products",
    "rcm_extrapolated",
)


def _key(value) -> str:
    return value if isinstance(value, str) else json.dumps(value, sort_keys=True, default=list)


def add_wv_angle_columns(
    df,
    footprint: str = "Footprint",
    lon: str = "ref_lon",
    lat: str = "ref_lat",
    *,
    r_s_km: float | None = None,
    window: int | str | None = "auto",
    on_outside: str = "nan",
    on_error: str = "raise",
):
    """Return a copy of ``df`` with the WV incidence / elevation / heading columns.

    Parameters
    ----------
    df:
        A pandas DataFrame, one row per reference point.
    footprint:
        Column holding the WV **product** footprint (WKT, GeoJSON string /
        dict or a list of rings).  Rows sharing a footprint are computed
        together.  A single-imagette polygon is not enough (see
        :func:`~s1_geometry.wv.estimate_wv_angles`).
    lon, lat:
        Columns holding the reference point longitude / latitude (deg).
    r_s_km:
        Satellite geocentric distance (km); ``None`` (default) uses the
        metadata-only orbit model.
    window:
        Passed to :func:`~s1_geometry.wv.estimate_wv_angles` (default
        ``"auto"``).
    on_outside:
        ``"nan"`` (default) or ``"raise"`` for reference points outside every
        imagette of their footprint.
    on_error:
        ``"raise"`` (default) or ``"nan"``: what to do when a footprint cannot
        be processed (malformed, fewer than 4 imagettes, ...).

    Returns
    -------
    pandas.DataFrame
        A copy of ``df`` with the :data:`WV_COLUMNS` added (the elevation is
        the radar elevation angle of the ESA L2 OCN convention, the heading is
        clockwise from North).
    """
    if on_error not in ("raise", "nan"):
        raise ValueError(f"on_error must be 'raise' or 'nan', got {on_error!r}")
    out = df.copy()
    n = len(out)
    values = {name: np.full(n, np.nan) for name in WV_COLUMNS}
    keys = np.array([_key(v) for v in out[footprint].to_numpy()], dtype=object)
    lons = out[lon].to_numpy(dtype=float)
    lats = out[lat].to_numpy(dtype=float)
    import pandas as pd

    groups = pd.Series(keys).groupby(keys, sort=False).indices
    for rows in groups.values():
        geom = out[footprint].iloc[rows[0]]
        try:
            res = estimate_wv_angles(geom, r_s_km, lons[rows], lats[rows],
                                     window=window, on_outside=on_outside)
        except ValueError:
            if on_error == "raise":
                raise
            continue
        values["sar_incidence_angle"][rows] = res.incidence_deg
        values["sar_elevation_angle"][rows] = res.elevation_deg
        values["sar_ground_heading"][rows] = res.heading_deg
        sub = res.subswath.astype(float)
        sub[np.isnan(res.incidence_deg)] = np.nan
        values["sar_wv_subswath"][rows] = sub
    for name, column in values.items():
        out[name] = column
    return out


def add_rcm_angle_columns(
    df,
    geometry: str = "geometry",
    orbit: str = "orbitDirection",
    beam: str = "beamMnemonic",
    lon: str | None = None,
    lat: str | None = None,
    *,
    on_error: str = "nan",
):
    """Return a copy of ``df`` with the :data:`RCM_COLUMNS` added (RCM catalogue table).

    Parameters
    ----------
    df:
        A pandas DataFrame, one row per RCM product (the EODMS catalogue columns are used as
        they come: WKB ``geometry``, ``orbitDirection``, ``beamMnemonic``).
    geometry, orbit, beam:
        Names of the footprint, pass-direction and beam columns.
    lon, lat:
        Columns holding a reference point per row (deg).  Without them the reference point is
        the footprint centre.
    on_error:
        ``"nan"`` (default) or ``"raise"`` for a footprint that cannot be parsed.

    Returns
    -------
    pandas.DataFrame
        A copy of ``df`` with the :data:`RCM_COLUMNS` added.  ``rcm_product_heading`` is the
        footprint's own heading, filled for every product; ``sar_ground_heading`` is the heading
        at the reference point (meridian convergence across the swath included), NaN where the
        point is outside the swath.  Incidence and elevation are NaN where the beam has no
        calibrated profile (``rcm_angles_calibrated`` False) or the point lies outside the swath.
        ``rcm_heading_offset`` is the footprint heading minus the circular-orbit azimuth, not an
        error estimate.
    """
    if on_error not in ("raise", "nan"):
        raise ValueError(f"on_error must be 'raise' or 'nan', got {on_error!r}")
    out = df.copy()
    n = len(out)
    cols = {name: np.full(n, np.nan) for name in RCM_COLUMNS}
    cols["rcm_angles_calibrated"] = np.zeros(n, dtype=bool)
    cols["rcm_extrapolated"] = np.zeros(n, dtype=bool)
    cols["rcm_n_products"] = np.zeros(n, dtype=int)
    profiles = load_rcm_profiles()
    lons = out[lon].to_numpy(dtype=float) if lon else None
    lats = out[lat].to_numpy(dtype=float) if lat else None
    geoms, orbits, beams = (out[c].to_numpy() for c in (geometry, orbit, beam))
    for i in range(n):
        try:
            if lons is None:
                centre = rcm_footprint(geoms[i], orbits[i]).frame
                ref_lon, ref_lat = ((centre.lon0 + 180.0) % 360.0) - 180.0, centre.lat0
            else:
                ref_lon, ref_lat = lons[i], lats[i]
            r = estimate_rcm_angles(geoms[i], ref_lon, ref_lat, orbits[i], beams[i],
                                    on_outside="nan", profiles=profiles)
        except (ValueError, TypeError):
            if on_error == "raise":
                raise
            continue
        cols["sar_incidence_angle"][i] = r.incidence_deg
        cols["sar_elevation_angle"][i] = r.elevation_deg
        cols["sar_ground_heading"][i] = r.heading_deg
        cols["rcm_product_heading"][i] = r.heading_product_deg
        cols["rcm_heading_offset"][i] = r.heading_offset_deg
        cols["rcm_dfrac"][i] = r.dfrac
        cols["rcm_angles_calibrated"][i] = r.calibrated
        cols["rcm_n_products"][i] = r.n_products
        cols["rcm_extrapolated"][i] = r.extrapolated
    for name, column in cols.items():
        out[name] = column
    return out
