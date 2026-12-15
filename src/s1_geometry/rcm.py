"""RADARSAT Constellation Mission (RCM): incidence, elevation and heading from the footprint.

The same idea as the Sentinel-1 chains, for the RCM products of the EODMS catalogue: the
footprint polygon, the pass direction and the beam mnemonic are all that is needed, no SAR data and
no orbit file.  The catalogue gives every product a closed 4-vertex polygon (checked on all
2,580,856 products of 2019-12 to 2026-12), right-looking, with ``orbitDirection`` always present;
the vertex order is **not** reliable (2,087 clockwise rings), so nothing here depends on it.

Heading
    Geometric, no calibration: the along-track edge family of the polygon, told apart from the
    across-track one by alignment with the circular-orbit ground-track azimuth.  It is one value
    per footprint (the flight direction at the scene centre); :meth:`RCMFootprint.heading_at` adds
    the turn of the heading across the swath, ``dx * tan(lat) / R`` (meridian convergence), to the
    right of the flight for an ascending pass and to the left for a descending one.  Validated
    against the L1 geolocation grid on 1,689 products (3 satellites, 9 beams, below 57 deg):
    0.066 deg RMSE per product, 0.067 deg at a range pixel with the convergence term (0.43 deg
    without), 0.080 deg over every sampled point of the scene.  See ``docs/certification.rst``.

Incidence and elevation
    Per-beam cubic profiles of ``dfrac``, the across-track fraction (0 on the near range line, 1 on
    the far one), fitted by ``scripts/calibrate_rcm_beams.py`` on the L1 annotations and stored in
    ``data/rcm_beam_profiles.json``.  The catalogue ``incidenceAngle`` is deliberately **not** used:
    it is one value per beam *mode* (52 for both SC50MA and SC50MC, whose real incidence ranges are
    18.9-46.1 and 34.2-54.9 deg).  A beam without a profile returns NaN, never a borrowed number.
    A straight line between the edge incidences, the way the Sentinel-1 chains cross the swath, is
    1.5-1.8 deg off at mid-swath on RCM.

Nothing is validated above 57 deg of latitude (36 % of the catalogue is above 67 deg): the L1
archive has no product there.  ``extrapolated`` and ``heading_validated`` say so per point.
"""

from __future__ import annotations

import json
import math
import struct
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

import numpy as np

from s1_geometry.footprint import ASCENDING, DESCENDING, _as_point_array

__all__ = [
    "RCM_DFRAC_TOLERANCE",
    "RCM_EXTRAPOLATION_MARGIN_DEG",
    "RCM_HEADING_UNCERTAINTY_DEG",
    "RCM_HEADING_VALIDATED_LAT_DEG",
    "RCM_ORBIT_INCLINATION_DEG",
    "RCM_PROFILE_FILE",
    "RCMAngles",
    "RCMFootprint",
    "estimate_rcm_angles",
    "load_rcm_profiles",
    "rcm_expected_heading_deg",
    "rcm_footprint",
]

_EARTH_RADIUS_KM = 6371.0
_KM_PER_DEG = 2.0 * math.pi * _EARTH_RADIUS_KM / 360.0

#: Orbit inclination (deg), used only to tell the along-track edge family from the across-track
#: one through the circular-orbit ground-track azimuth ``sin(az) = cos(i) / cos(lat)``.
#: Approximate on purpose: it picks between two near-perpendicular families and enters no result.
RCM_ORBIT_INCLINATION_DEG = 97.74

#: The shipped per-beam profiles (written by ``scripts/calibrate_rcm_beams.py``).
RCM_PROFILE_FILE = Path(__file__).with_name("data") / "rcm_beam_profiles.json"

#: ``dfrac`` slack around [0, 1] for a reference point to count as inside the swath.
RCM_DFRAC_TOLERANCE = 0.02

#: A reference point further than this many degrees of latitude outside the calibration data of
#: its beam is flagged ``extrapolated`` (incidence error grows with latitude).
RCM_EXTRAPOLATION_MARGIN_DEG = 10.0

#: Heading uncertainty (deg) inside the validated range: the p95 of the per-product RMSE over
#: every sampled point of the scene is 0.12 deg, of the per-pixel RMSE 0.09 deg (1,689 products).
RCM_HEADING_UNCERTAINTY_DEG = 0.15

#: Absolute latitude (deg) up to which the heading is validated (the L1 archive stops at 57 N).
RCM_HEADING_VALIDATED_LAT_DEG = 57.0


# --- ring parsing ----------------------------------------------------------------------------

def _read_wkb_polygon(blob: bytes) -> np.ndarray:
    """Exterior ring of a 2D WKB polygon as an ``(n, 2)`` lon/lat array."""
    if len(blob) < 13:
        raise ValueError("WKB too short for a polygon")
    order = "<" if blob[0] == 1 else ">"
    kind, rings = struct.unpack(order + "II", blob[1:9])
    if kind != 3 or rings < 1:
        raise ValueError(f"WKB is not a polygon (type {kind}, {rings} rings)")
    n = struct.unpack(order + "I", blob[9:13])[0]
    if len(blob) < 13 + 16 * n:
        raise ValueError("WKB truncated")
    return np.array(struct.unpack(order + f"{2 * n}d", blob[13:13 + 16 * n])).reshape(n, 2)


def _rcm_corners(geom) -> np.ndarray:
    """The 4 corners ``(4, 2)`` (lon, lat) of a catalogue footprint, closing vertex dropped.

    Accepts WKB bytes (the EODMS ``geometry`` column), a WKT ``POLYGON`` string, a GeoJSON Polygon
    (dict or string) or a sequence of (lon, lat) vertices, as the Sentinel-1 estimators do.
    """
    if isinstance(geom, bytes | bytearray | memoryview):
        points = _read_wkb_polygon(bytes(geom))
    else:
        points = _as_point_array(geom)
    if len(points) >= 2 and np.allclose(points[0], points[-1]):
        points = points[:-1]
    if len(points) != 4:
        raise ValueError(f"expected a 4-corner RCM footprint, got {len(points)} vertices")
    if not np.isfinite(points).all() or np.abs(points[:, 1]).max() > 90.0:
        raise ValueError("ring has non-finite or out-of-range coordinates")
    return points


def _unwrap_lon(lon, ref):
    """Longitudes shifted by multiples of 360 deg to lie within 180 deg of ``ref``."""
    return (np.asarray(lon, dtype=float) - ref + 180.0) % 360.0 - 180.0 + ref


def _orbit_key(orbit_direction: str) -> str:
    key = str(orbit_direction).strip().lower()
    if key not in (ASCENDING, DESCENDING):
        raise ValueError(
            f"orbit direction must be 'Ascending' or 'Descending', got {orbit_direction!r}")
    return key


def _look_sign(look: str) -> float:
    """+1 for a right-looking radar (RCM, most of RADARSAT-2), -1 for a left-looking one."""
    key = str(look).strip().lower()
    if key not in ("right", "left"):
        raise ValueError(f"look orientation must be 'Right' or 'Left', got {look!r}")
    return 1.0 if key == "right" else -1.0


def rcm_expected_heading_deg(
    lat: float, orbit_direction: str, inclination_deg: float = RCM_ORBIT_INCLINATION_DEG
) -> float:
    """Circular-orbit ground-track azimuth (deg, clockwise from north) at ``lat``.

    The yardstick of :attr:`RCMFootprint.heading_offset_deg`.  Inside the validated range it is
    itself ~3 deg off (RMSE against the L1 grid), so the offset is not an error estimate.
    ``inclination_deg`` is the orbit's (RCM by default; RADARSAT-2 passes its own).
    """
    key = _orbit_key(orbit_direction)
    ratio = math.cos(math.radians(inclination_deg)) / max(
        math.cos(math.radians(lat)), 1e-6)
    az = math.degrees(math.asin(max(-1.0, min(1.0, ratio))))
    return (az if key == ASCENDING else 180.0 - az) % 360.0


# --- footprint geometry ----------------------------------------------------------------------

@dataclass(frozen=True)
class _LocalFrame:
    """Local (east, north) km frame centred on a footprint, longitudes unwrapped around it."""

    lon0: float
    lat0: float

    def xy(self, lon, lat) -> np.ndarray:
        lon = _unwrap_lon(lon, self.lon0)
        east = (lon - self.lon0) * _KM_PER_DEG * math.cos(math.radians(self.lat0))
        north = (np.asarray(lat, dtype=float) - self.lat0) * _KM_PER_DEG
        return np.stack([east, north], axis=-1)


@dataclass(frozen=True)
class RCMFootprint:
    """Near/far range lines, flight direction and heading of one RCM footprint.

    ``frame`` converts lon/lat to the local km frame; ``near_mid`` / ``far_mid`` are the midpoints
    of the near and far range lines (the two edges parallel to the flight) in that frame;
    ``flight`` and ``look`` are unit (east, north) vectors, ``look`` being 90 deg clockwise of
    ``flight`` for a right-looking radar (RCM, and RADARSAT-2 unless ``look_sign`` is -1) and 90
    deg counter-clockwise for a left-looking one.

    ``heading_deg`` is the footprint's own heading; :meth:`heading_at` gives it at a point.
    ``heading_offset_deg`` is the footprint heading minus the circular-orbit azimuth at the
    footprint latitude, reported and never applied.
    """

    frame: _LocalFrame
    corners_xy: np.ndarray
    near_mid: np.ndarray
    far_mid: np.ndarray
    flight: np.ndarray
    look: np.ndarray
    swath_km: float
    heading_deg: float
    heading_offset_deg: float
    ascending: bool = True
    look_sign: float = 1.0

    def dfrac(self, lon, lat):
        """Across-track position, 0 on the near range line and 1 on the far one.

        Measured perpendicular to the flight: lines of constant incidence run parallel to the
        range lines, so a skewed footprint must not leak its along-track skew into the fraction.
        """
        return (self.frame.xy(lon, lat) - self.near_mid) @ self.look / self.swath_km

    def contains(self, lon, lat, tol_km: float = 0.5):
        """Whether points lie inside the quadrilateral (boundary and ``tol_km`` included)."""
        p = np.atleast_2d(self.frame.xy(lon, lat))
        c = self.corners_xy
        inside = np.ones(len(p), dtype=bool)
        nxt = np.roll(c, -1, axis=0)
        sign = np.sign(np.sum(c[:, 0] * nxt[:, 1] - nxt[:, 0] * c[:, 1]))  # +1: counter-clockwise
        for i in range(4):
            edge = c[(i + 1) % 4] - c[i]
            dist = (edge[0] * (p[:, 1] - c[i][1]) - edge[1] * (p[:, 0] - c[i][0])) / np.linalg.norm(
                edge)
            inside &= sign * dist >= -tol_km
        return inside

    def heading_at(self, lon, lat):
        """Flight heading (deg clockwise from north) at a point, convergence across the swath in.

        ``heading_deg`` is one value for the whole footprint, the direction at the scene centre.
        The true heading turns across the swath because the meridians converge: by
        ``dx * tan(lat) / R`` for a point ``dx`` km to the right of the centre line (to the right
        of the flight for an ascending pass, to the left for a descending one).  Against the L1
        geolocation grid (1,689 products, to 57 deg) this takes the error at a range pixel from
        0.43 to 0.067 deg RMSE; the fitted coefficient is 0.983, the residual 0.002 deg.  Beyond
        that latitude it is the same formula, not a validated one, and the small-angle form loses
        accuracy within a few degrees of the pole.

        Points outside the swath are extrapolated linearly; callers that want ``NaN`` there test
        :meth:`dfrac` first, as :func:`estimate_rcm_angles` does.
        """
        # distance to the right of the centre line: along ``look`` for a right-looking radar,
        # against it for a left-looking one
        x_km = self.look_sign * (self.dfrac(lon, lat) - 0.5) * self.swath_km
        lat0 = max(min(self.frame.lat0, 89.0), -89.0)
        turn = np.degrees(x_km / _EARTH_RADIUS_KM * math.tan(math.radians(lat0)))
        return (self.heading_deg + (turn if self.ascending else -turn)) % 360.0


def rcm_footprint(
    geom,
    orbit_direction: str,
    *,
    look: str = "right",
    inclination_deg: float = RCM_ORBIT_INCLINATION_DEG,
) -> RCMFootprint:
    """Range lines, flight direction and heading of a footprint given the pass direction.

    ``look`` is the antenna side (``"Right"`` / ``"Left"``, the catalogue ``lookOrientation``):
    it decides which of the two range lines is near.  ``inclination_deg`` only picks the
    along-track edge family (see :data:`RCM_ORBIT_INCLINATION_DEG`).
    """
    ascending = _orbit_key(orbit_direction) == ASCENDING
    look_sign = _look_sign(look)
    corners = _rcm_corners(geom)
    lat0 = float(corners[:, 1].mean())
    lon0 = float(_unwrap_lon(corners[:, 0], corners[0, 0]).mean())
    frame = _LocalFrame(lon0, lat0)
    p = frame.xy(corners[:, 0], corners[:, 1])
    # Edge families {0,2} (P0P1, P2P3) and {1,3} (P1P2, P3P0); in a parallelogram the two edges of
    # a family run in opposite directions around the ring, so (e_a - e_b) / 2 is their direction.
    e = [p[(i + 1) % 4] - p[i] for i in range(4)]
    families = (
        ((e[0] - e[2]) / 2.0, ((p[0] + p[1]) / 2.0, (p[2] + p[3]) / 2.0)),
        ((e[1] - e[3]) / 2.0, ((p[1] + p[2]) / 2.0, (p[3] + p[0]) / 2.0)),
    )
    expected_az = rcm_expected_heading_deg(lat0, orbit_direction, inclination_deg)
    az = math.radians(expected_az)
    expected = np.array([math.sin(az), math.cos(az)])

    def alignment(direction: np.ndarray) -> float:
        return abs(float(direction @ expected)) / float(np.linalg.norm(direction))

    direction, (mid_a, mid_b) = max(families, key=lambda fam: alignment(fam[0]))
    flight = direction / np.linalg.norm(direction)
    if flight @ expected < 0:
        flight = -flight
    look_vec = look_sign * np.array([flight[1], -flight[0]])
    near, far = (mid_a, mid_b) if mid_a @ look_vec <= mid_b @ look_vec else (mid_b, mid_a)
    swath = float((far - near) @ look_vec)
    if swath <= 0.0:
        raise ValueError("degenerate footprint: zero across-track width")
    heading = math.degrees(math.atan2(flight[0], flight[1])) % 360.0
    offset = (heading - expected_az + 180.0) % 360.0 - 180.0
    return RCMFootprint(
        frame, p, near, far, flight, look_vec, swath, heading, offset, ascending, look_sign)


# --- angles at a reference point -------------------------------------------------------------

@dataclass(frozen=True)
class RCMAngles:
    """Angles at one reference point.  Incidence / elevation are NaN when ``calibrated`` is False.

    ``heading_deg`` is the heading at the reference point (NaN outside the swath),
    ``heading_product_deg`` the footprint's own.  ``heading_uncertainty_deg`` is NaN where the
    heading is not validated (``heading_validated`` False, latitude above 57 deg).  The incidence /
    elevation uncertainties are the leave-one-product-out RMSE of the beam (NaN for a beam with
    fewer than 5 truth products); ``fit_rmse_*`` are residuals on the calibration data itself and
    say nothing about another product, which is why ``n_products`` travels with the result.
    """

    beam: str
    orbit_direction: str
    ref_lon: float
    ref_lat: float
    dfrac: float
    swath_km: float
    heading_deg: float
    heading_product_deg: float
    heading_offset_deg: float
    heading_uncertainty_deg: float
    heading_validated: bool
    incidence_deg: float
    elevation_deg: float
    incidence_uncertainty_deg: float
    elevation_uncertainty_deg: float
    calibrated: bool
    n_products: int
    extrapolated: bool
    fit_rmse_incidence_deg: float
    fit_rmse_elevation_deg: float


@lru_cache(maxsize=4)
def load_rcm_profiles(path: str | None = None) -> dict:
    """Per-beam profiles from JSON (``{}`` when no calibration has been written yet)."""
    target = Path(path) if path else RCM_PROFILE_FILE
    if not target.exists():
        return {}
    return json.loads(target.read_text())["beams"]


def estimate_rcm_angles(
    geom,
    ref_lon: float,
    ref_lat: float,
    orbit_direction: str,
    beam: str,
    *,
    on_outside: str = "raise",
    profiles: dict | None = None,
) -> RCMAngles:
    """Heading, incidence and elevation of an RCM product at ``(ref_lon, ref_lat)``.

    ``geom`` is the catalogue footprint (WKB bytes, WKT, GeoJSON or 4 vertices),
    ``orbit_direction`` the catalogue ``orbitDirection`` and ``beam`` the catalogue
    ``beamMnemonic``.  ``on_outside`` is ``"raise"`` or ``"nan"`` for a reference point beyond the
    swath (outside the polygon, or ``dfrac`` further than :data:`RCM_DFRAC_TOLERANCE` from
    [0, 1]).  ``profiles`` overrides the shipped calibration (see :func:`load_rcm_profiles`).
    """
    if on_outside not in ("raise", "nan"):
        raise ValueError(f"on_outside must be 'raise' or 'nan', got {on_outside!r}")
    fp = rcm_footprint(geom, orbit_direction)
    dfrac = float(fp.dfrac(ref_lon, ref_lat))
    inside = bool(fp.contains(ref_lon, ref_lat)[0]) and (
        -RCM_DFRAC_TOLERANCE <= dfrac <= 1 + RCM_DFRAC_TOLERANCE)
    if not inside and on_outside == "raise":
        raise ValueError(f"reference point ({ref_lon:.4f}, {ref_lat:.4f}) is outside the "
                         f"footprint (dfrac {dfrac:.3f})")
    table = load_rcm_profiles() if profiles is None else profiles
    prof = table.get(str(beam))
    nan = float("nan")
    incidence = elevation = fit_inc = fit_ele = unc_inc = unc_ele = nan
    n_products, extrapolated = 0, False
    if prof is not None:
        n_products = int(prof["n_products"])
        fit_inc, fit_ele = float(prof["rmse_incidence"]), float(prof["rmse_elevation"])
        unc_inc = float(prof.get("lopo_rmse_incidence", nan))
        unc_ele = float(prof.get("lopo_rmse_elevation", nan))
        lo, hi = prof["lat_range"]
        extrapolated = not (
            lo - RCM_EXTRAPOLATION_MARGIN_DEG <= ref_lat <= hi + RCM_EXTRAPOLATION_MARGIN_DEG)
        if inside:
            x = min(max(dfrac, 0.0), 1.0)
            incidence = float(np.polyval(prof["incidence"], x))
            elevation = float(np.polyval(prof["elevation"], x))
    heading = float(fp.heading_at(ref_lon, ref_lat)) if inside else nan
    if not inside:  # only reachable with on_outside='nan'
        dfrac = nan
    validated = abs(fp.frame.lat0) <= RCM_HEADING_VALIDATED_LAT_DEG
    return RCMAngles(
        beam=str(beam), orbit_direction=str(orbit_direction), ref_lon=float(ref_lon),
        ref_lat=float(ref_lat), dfrac=dfrac, swath_km=fp.swath_km, heading_deg=heading,
        heading_product_deg=fp.heading_deg, heading_offset_deg=fp.heading_offset_deg,
        heading_uncertainty_deg=RCM_HEADING_UNCERTAINTY_DEG if validated else nan,
        heading_validated=validated, incidence_deg=incidence, elevation_deg=elevation,
        incidence_uncertainty_deg=unc_inc, elevation_uncertainty_deg=unc_ele,
        calibrated=prof is not None, n_products=n_products, extrapolated=extrapolated,
        fit_rmse_incidence_deg=fit_inc, fit_rmse_elevation_deg=fit_ele)
