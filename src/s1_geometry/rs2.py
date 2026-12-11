"""RADARSAT-2 (RS2): incidence, elevation and heading from the catalogue footprint.

The same idea as the RCM chain (:mod:`s1_geometry.rcm`), for the RADARSAT-2 entries of the EODMS
catalogue: the 4-corner footprint polygon, the pass direction, the look side and the beam
mnemonic (``position``) are all that is needed, no SAR data and no orbit file.  The catalogue
lists the RAW acquisitions (about 75 s, ~520 km for a ScanSAR Wide segment); the footprint is the
swath of the L1 product made from it (the range lines agree with the L1 edges to 0.3 +- 0.75 km).

What differs from RCM, and why this is not just the RCM model with other numbers:

* **RADARSAT-2 looks left as well as right** (2.5 % of the catalogue, half of the Standard 5
  segments).  ``look`` decides which range line is near; the heading does not depend on it.
* **The footprint edges are not straight in a flat frame.**  A ScanSAR segment is ~520 km long, and
  in a local east/north frame the lines of constant range curve by ~1 km at its ends (more at high
  latitude, where the meridians converge): 0.10-0.25 deg of incidence.  The cross-track position
  is therefore measured from the great circle through the middles of the two short edges, on
  the unit sphere, where the range lines are straight (0.3-0.5 km on 541 products to 57 deg).
* **Incidence is the geometry, with one number per beam.**  Incidence and elevation follow from the
  swath position, the satellite height and one beam constant, the far-edge elevation angle; there
  is no cubic profile to fit per beam.  The satellite height is a harmonic of the argument of
  latitude (the orbit's eccentricity and the oblateness of the Earth), fitted to 11 state vectors
  per product and good to 0.11 km.  Only the beams with an L1 product in the archive have their
  constant measured (``data/rs2_beams.json``); the catalogue ``incidenceAngle`` (the integer
  far-edge incidence of the beam) can stand in for the others when asked for, flagged and with a
  larger uncertainty.

Heading
    The direction of the small circles around the same pole, ``pole x point``: one formula that
    holds the meridian convergence across the swath and the turn along the (long) scene.

Nothing is validated above 57 deg of latitude or below 51 deg south, and only for ScanSAR beams
(``SCWA`` 534 products, ``SCWB`` / ``SCNA`` / ``SCNB`` two each): the local L1 archive has nothing
else.  ``extrapolated``, ``heading_validated`` and ``anchor`` say so per point.
"""

from __future__ import annotations

import json
import math
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

import numpy as np

from s1_geometry.footprint import ASCENDING
from s1_geometry.rcm import (
    _look_sign,
    _orbit_key,
    _rcm_corners,
    rcm_expected_heading_deg,
)

__all__ = [
    "RS2_BEAM_FILE",
    "RS2_CATALOGUE_ANCHOR_UNCERTAINTY_DEG",
    "RS2_CATALOGUE_FAR_EDGE_OFFSET_DEG",
    "RS2_DFRAC_TOLERANCE",
    "RS2_EXTRAPOLATION_MARGIN_DEG",
    "RS2_HEADING_UNCERTAINTY_DEG",
    "RS2_ORBIT_INCLINATION_DEG",
    "RS2_VALIDATED_LAT_RANGE_DEG",
    "RS2Angles",
    "RS2Footprint",
    "estimate_rs2_angles",
    "load_rs2_beams",
    "rs2_footprint",
    "rs2_satellite_height_m",
]

_WGS84_A = 6378137.0
_WGS84_E2 = 0.0066943799901413165

#: Orbit inclination (deg).  Only used to tell the along-track edge family from the across-track one
#: and as the argument-of-latitude scale of the height model; it enters no result otherwise.
RS2_ORBIT_INCLINATION_DEG = 98.6

#: The shipped beam constants and orbit-height coefficients (``scripts/calibrate_rs2_beams.py``).
RS2_BEAM_FILE = Path(__file__).with_name("data") / "rs2_beams.json"

#: ``dfrac`` slack around [0, 1] for a reference point to count as inside the swath.
RS2_DFRAC_TOLERANCE = 0.02

#: A point further than this many degrees of latitude outside the calibration data of its beam is
#: flagged ``extrapolated``.
RS2_EXTRAPOLATION_MARGIN_DEG = 10.0

#: Latitude range (deg) in which the heading was validated (the local L1 archive spans -50.6 to
#: +56.8 deg).
RS2_VALIDATED_LAT_RANGE_DEG = (-51.0, 57.0)

#: Heading uncertainty (deg) inside the validated range: the p95 over every sampled point of the
#: scene (three along-track positions x range pixels) of 547 products.
RS2_HEADING_UNCERTAINTY_DEG = 0.15

#: The true far-edge incidence minus the catalogue ``incidenceAngle`` (deg): 0.41 / 0.55 / 0.56 /
#: 0.72 on SCWA / SCNA / SCNB / SCWB, mean 0.56.  The integer is a design value for the beam's outer
#: edge, not a truncation of a measurement; four beams cannot say it holds for all of them.
RS2_CATALOGUE_FAR_EDGE_OFFSET_DEG = 0.55

#: Uncertainty (deg) of an incidence taken from the catalogue integer: the full width of a 1 deg
#: quantisation (0.29 deg RMS), the figure to assume where the offset above is untested.
RS2_CATALOGUE_ANCHOR_UNCERTAINTY_DEG = 0.3


# --- the sphere ------------------------------------------------------------------------------


def _unit(lon, lat) -> np.ndarray:
    """Unit vector of the geocentric direction of a point on the WGS84 ellipsoid, ``(..., 3)``."""
    lon, lat = np.radians(np.asarray(lon, float)), np.radians(np.asarray(lat, float))
    n = _WGS84_A / np.sqrt(1.0 - _WGS84_E2 * np.sin(lat) ** 2)
    v = np.stack(
        [
            n * np.cos(lat) * np.cos(lon),
            n * np.cos(lat) * np.sin(lon),
            n * (1.0 - _WGS84_E2) * np.sin(lat),
        ],
        axis=-1,
    )
    return v / np.linalg.norm(v, axis=-1, keepdims=True)


def _normalise(v: np.ndarray) -> np.ndarray:
    return v / np.linalg.norm(v, axis=-1, keepdims=True)


def _enu(unit_vector: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """East and north unit vectors at the point(s) ``unit_vector`` (geocentric directions)."""
    east = _normalise(
        np.stack(
            [-unit_vector[..., 1], unit_vector[..., 0], np.zeros_like(unit_vector[..., 0])], axis=-1
        )
    )
    north = np.cross(unit_vector, east)
    return east, north


def _azimuth_deg(direction: np.ndarray, at: np.ndarray) -> np.ndarray:
    """Azimuth (deg clockwise from north) of a tangent vector ``direction`` at the point ``at``."""
    east, north = _enu(at)
    heading = np.arctan2(np.sum(direction * east, -1), np.sum(direction * north, -1))
    return np.degrees(heading) % 360.0


def _cross_radius_m(lat_deg, heading_deg):
    """Radius of curvature (m) of the normal section perpendicular to the flight."""
    s2 = np.sin(np.radians(lat_deg)) ** 2
    meridian = _WGS84_A * (1.0 - _WGS84_E2) / (1.0 - _WGS84_E2 * s2) ** 1.5
    prime = _WGS84_A / np.sqrt(1.0 - _WGS84_E2 * s2)
    az = np.radians(np.asarray(heading_deg, float) + 90.0)
    return 1.0 / (np.cos(az) ** 2 / meridian + np.sin(az) ** 2 / prime)


# --- the orbit -------------------------------------------------------------------------------


def _argument_of_latitude(lat_deg, ascending: bool):
    """Argument of latitude (rad) of a circular orbit of inclination
    :data:`RS2_ORBIT_INCLINATION_DEG` whose satellite is at geodetic latitude ``lat_deg``."""
    lat = np.radians(np.asarray(lat_deg, float))
    gc = np.arctan((1.0 - _WGS84_E2) * np.tan(lat))  # geocentric latitude
    s = np.clip(np.sin(gc) / math.sin(math.radians(RS2_ORBIT_INCLINATION_DEG)), -1.0, 1.0)
    u = np.arcsin(s)
    return u if ascending else math.pi - u


def rs2_satellite_height_m(lat_deg, orbit_direction: str, coefficients=None):
    """Height (m) of the satellite above the ellipsoid at latitude ``lat_deg``.

    ``h(u) = c0 + c1 cos u + c2 sin u + c3 cos 2u + c4 sin 2u`` with ``u`` the argument of
    latitude: the first harmonic is the orbit's eccentricity, the second the oblateness of the Earth
    (and the short-period terms of the gravity field).  It is fitted to the state vectors of the L1
    products and is good to 0.11 km (ten times the range that matters to the angles), and being
    harmonic it continues sensibly past the latitudes of the calibration data.
    """
    if coefficients is None:
        coefficients = load_rs2_beams()["orbit"]["height_coefficients_m"]
    c = np.asarray(coefficients, float)
    u = _argument_of_latitude(lat_deg, _orbit_key(orbit_direction) == ASCENDING)
    return c[0] + c[1] * np.cos(u) + c[2] * np.sin(u) + c[3] * np.cos(2 * u) + c[4] * np.sin(2 * u)


# --- footprint -------------------------------------------------------------------------------


@dataclass(frozen=True)
class RS2Footprint:
    """Range lines, flight direction and heading of one RS2 footprint, on the unit sphere.

    ``pole`` is the pole of the great circle through the middles of the two short edges, oriented
    so that the cross-track angle ``asin(pole . p)`` increases toward the far range; ``xi_near`` and
    ``xi_far`` are the cross-track angles (rad) of the two range lines, which are straight in this
    frame.  ``centre`` is the unit vector of the footprint centre and ``flight`` the unit
    tangent of the flight direction there.

    ``heading_deg`` is the heading at the footprint centre; :meth:`heading_at` gives it at any
    point.  ``heading_offset_deg`` is the footprint heading minus the circular-orbit azimuth at the
    footprint latitude, reported and never applied.
    """

    centre: np.ndarray
    corners: np.ndarray
    pole: np.ndarray
    xi_near: float
    xi_far: float
    flight: np.ndarray
    heading_sign: float
    heading_deg: float
    heading_offset_deg: float
    ascending: bool
    look_sign: float
    lat0: float
    lon0: float

    @property
    def delta_xi(self) -> float:
        """Cross-track width of the swath in radians of arc."""
        return self.xi_far - self.xi_near

    @property
    def swath_km(self) -> float:
        """Cross-track width of the swath in km."""
        return float(self.delta_xi * _cross_radius_m(self.lat0, self.heading_deg) / 1e3)

    def dfrac(self, lon, lat):
        """Across-track position, 0 on the near range line and 1 on the far one."""
        xi = np.arcsin(np.clip(_unit(lon, lat) @ self.pole, -1.0, 1.0))
        return (xi - self.xi_near) / self.delta_xi

    def contains(self, lon, lat, tol_km: float = 2.0):
        """Whether points lie inside the quadrilateral (boundary and ``tol_km`` included).

        Tested in the gnomonic projection at the centre, where great-circle edges are straight.
        """
        q = np.atleast_2d(_unit(lon, lat))
        east, north = _enu(self.centre)
        scale = _cross_radius_m(self.lat0, self.heading_deg) / 1e3

        def project(v):
            depth = np.maximum(v @ self.centre, 1e-9)
            return np.stack([(v @ east) / depth, (v @ north) / depth], axis=-1) * scale

        c, p = project(self.corners), project(q)
        nxt = np.roll(c, -1, axis=0)
        sign = np.sign(np.sum(c[:, 0] * nxt[:, 1] - nxt[:, 0] * c[:, 1]))
        inside = (q @ self.centre) > 0.1
        for i in range(4):
            edge = c[(i + 1) % 4] - c[i]
            dist = (edge[0] * (p[:, 1] - c[i][1]) - edge[1] * (p[:, 0] - c[i][0])) / np.linalg.norm(
                edge
            )
            inside &= sign * dist >= -tol_km
        return inside

    def heading_at(self, lon, lat):
        """Flight heading (deg clockwise from north) at points, the direction of the small circles
        around :attr:`pole` there.

        One formula for the two ways the heading turns: across the swath (meridians converge) and
        along the scene (a 520 km segment is long enough for a degree).
        """
        q = _unit(lon, lat)
        return _azimuth_deg(self.heading_sign * np.cross(self.pole, q), q)


def rs2_footprint(geom, orbit_direction: str, look: str = "Right") -> RS2Footprint:
    """Range lines, flight direction and heading of a footprint given the pass and the look side."""
    ascending = _orbit_key(orbit_direction) == ASCENDING
    look_sign = _look_sign(look)
    corners = _rcm_corners(geom)
    v = _unit(corners[:, 0], corners[:, 1])
    centre = _normalise(v.sum(axis=0))
    lat0 = float(np.degrees(np.arcsin(centre[2])))
    lat0 = float(np.degrees(np.arctan(np.tan(np.radians(lat0)) / (1.0 - _WGS84_E2))))  # geodetic
    lon0 = float(np.degrees(np.arctan2(centre[1], centre[0])))
    east, north = _enu(centre)
    az = math.radians(rcm_expected_heading_deg(lat0, orbit_direction, RS2_ORBIT_INCLINATION_DEG))
    expected = math.sin(az) * east + math.cos(az) * north

    # Edge families as same-direction pairs: (P0->P1, P3->P2) and (P1->P2, P0->P3); the along-track
    # one is the family best aligned with the circular-orbit azimuth.
    families = (((0, 1), (3, 2)), ((1, 2), (0, 3)))

    def alignment(fam):
        (i, j), (k, m) = fam
        d = (v[j] - v[i] + v[m] - v[k]) / 2.0
        return abs(float(d @ expected)) / float(np.linalg.norm(d))

    (i, j), (k, m) = max(families, key=alignment)
    start, end = _normalise(v[i] + v[k]), _normalise(v[j] + v[m])  # the middles of the short edges
    along = _normalise(end - start)
    flight_sign = 1.0 if float(along @ expected) > 0 else -1.0
    flight = flight_sign * along
    flight = _normalise(flight - (flight @ centre) * centre)
    right = np.cross(flight, centre)  # to the right of the flight, tangent at the centre
    pole = _normalise(np.cross(start, end))
    if float(pole @ (look_sign * right)) < 0:  # cross-track angle grows toward the far range
        pole = -pole
    xi_a = float(np.arcsin(np.clip(v[[i, j]] @ pole, -1, 1)).mean())
    xi_b = float(np.arcsin(np.clip(v[[k, m]] @ pole, -1, 1)).mean())
    xi_near, xi_far = min(xi_a, xi_b), max(xi_a, xi_b)
    if xi_far - xi_near <= 0.0:
        raise ValueError("degenerate footprint: zero across-track width")
    # the heading's sign: the direction of travel is the one along the ring's flight direction
    sign = 1.0 if float(np.cross(pole, centre) @ flight) > 0 else -1.0
    heading = float(_azimuth_deg(sign * np.cross(pole, centre), centre))
    expected_az = rcm_expected_heading_deg(lat0, orbit_direction, RS2_ORBIT_INCLINATION_DEG)
    offset = (heading - expected_az + 180.0) % 360.0 - 180.0
    return RS2Footprint(
        centre,
        v,
        pole,
        xi_near,
        xi_far,
        flight,
        sign,
        heading,
        offset,
        ascending,
        look_sign,
        lat0,
        lon0,
    )


# --- angles at a reference point -------------------------------------------------------------


@dataclass(frozen=True)
class RS2Angles:
    """Angles at one reference point.  Incidence / elevation are NaN where ``anchor`` is ``"none"``.

    ``anchor`` says where the beam constant came from: ``"beam"`` (measured on L1 products of that
    beam, ``calibrated`` True), ``"catalogue"`` (the catalogue ``incidenceAngle`` standing in for
    it, ``calibrated`` False, uncertainty :data:`RS2_CATALOGUE_ANCHOR_UNCERTAINTY_DEG`) or
    ``"none"`` (the beam has no constant and no catalogue incidence was offered).

    ``heading_deg`` is the heading at the reference point (NaN outside the swath),
    ``heading_product_deg`` the footprint's own.  ``heading_uncertainty_deg`` is NaN where the
    heading is not validated.  For a calibrated beam the incidence / elevation uncertainties are
    the leave-one-product-out RMSE of the beam (NaN below 5 truth products); ``fit_rmse_*`` are
    residuals on the calibration data themselves and say nothing about another product, which is
    why ``n_products`` travels with the result.
    """

    beam: str
    orbit_direction: str
    look: str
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
    anchor: str
    n_products: int
    extrapolated: bool
    fit_rmse_incidence_deg: float
    fit_rmse_elevation_deg: float
    satellite_height_km: float


@lru_cache(maxsize=4)
def _load(path: str | None = None) -> dict:
    target = Path(path) if path else RS2_BEAM_FILE
    if not target.exists():
        return {"orbit": {"height_coefficients_m": [795000.0, 0, 0, 0, 0]}, "beams": {}}
    return json.loads(target.read_text())


def load_rs2_beams(path: str | None = None) -> dict:
    """The shipped beam constants and orbit-height coefficients (JSON), or those of ``path``."""
    return _load(path)


def _profile(dfrac, delta_xi, lat_deg, heading_deg, height_m, eps_far_deg):
    """Incidence and elevation (deg) at ``dfrac`` from the far-edge elevation ``eps_far_deg``.

    Local-sphere geometry of the cross-track plane, radius ``R`` the radius of curvature of the
    normal section perpendicular to the flight, the satellite at ``R + h``: the far edge sits at
    the Earth-central angle ``phi_far = theta_far - eps_far`` from the nadir (incidence = off-nadir
    angle + central angle), and a point ``(1 - dfrac)`` of the swath nearer to the radar is
    ``(1 - dfrac) * delta_xi`` closer.  The exact ellipsoidal solution scores the same against the
    L1 grid (0.125 deg against 0.121 deg); the sphere is the cheap one.
    """
    radius = _cross_radius_m(lat_deg, heading_deg)
    r = radius + height_m
    eps_far = np.radians(eps_far_deg)
    theta_far = np.arcsin(np.clip(r / radius * np.sin(eps_far), -1.0, 1.0))
    phi = (theta_far - eps_far) - (1.0 - dfrac) * delta_xi
    eps = np.arctan2(radius * np.sin(phi), r - radius * np.cos(phi))
    return np.degrees(phi + eps), np.degrees(eps)


def _eps_far_from_incidence(theta_far_deg, lat_deg, heading_deg, height_m):
    """Far-edge elevation (deg) that gives the far-edge incidence ``theta_far_deg``."""
    radius = _cross_radius_m(lat_deg, heading_deg)
    return float(
        np.degrees(np.arcsin(radius / (radius + height_m) * math.sin(math.radians(theta_far_deg))))
    )


def estimate_rs2_angles(
    geom,
    ref_lon: float,
    ref_lat: float,
    orbit_direction: str,
    beam: str,
    look: str = "Right",
    *,
    catalogue_incidence: float | None = None,
    on_outside: str = "raise",
    profiles: dict | None = None,
) -> RS2Angles:
    """Heading, incidence and elevation of an RS2 product at ``(ref_lon, ref_lat)``.

    ``geom`` is the catalogue footprint (WKB bytes, WKT, GeoJSON or 4 vertices),
    ``orbit_direction`` the catalogue ``orbitDirection``, ``look`` the catalogue
    ``lookOrientation`` and ``beam`` the catalogue ``position`` (``"SCWA"``, ``"XF0W2"``, ...).

    A beam with no constant of its own gives NaN incidence and elevation, unless
    ``catalogue_incidence`` (the catalogue ``incidenceAngle``) is passed: the constant is then taken
    from it, as the far-edge incidence plus :data:`RS2_CATALOGUE_FAR_EDGE_OFFSET_DEG`, and the
    result is flagged ``anchor="catalogue"``.  That is an estimate, not a calibration: the offset
    was measured on four ScanSAR beams (0.41-0.72 deg) and not on the beams it is applied to.

    ``on_outside`` is ``"raise"`` or ``"nan"`` for a reference point beyond the swath (outside the
    polygon, or ``dfrac`` further than :data:`RS2_DFRAC_TOLERANCE` from [0, 1]).  ``profiles``
    overrides the shipped calibration (see :func:`load_rs2_beams`).
    """
    if on_outside not in ("raise", "nan"):
        raise ValueError(f"on_outside must be 'raise' or 'nan', got {on_outside!r}")
    fp = rs2_footprint(geom, orbit_direction, look)
    dfrac = float(fp.dfrac(ref_lon, ref_lat))
    inside = bool(fp.contains(ref_lon, ref_lat)[0]) and (
        -RS2_DFRAC_TOLERANCE <= dfrac <= 1 + RS2_DFRAC_TOLERANCE
    )
    if not inside and on_outside == "raise":
        raise ValueError(
            f"reference point ({ref_lon:.4f}, {ref_lat:.4f}) is outside the "
            f"footprint (dfrac {dfrac:.3f})"
        )
    table = load_rs2_beams() if profiles is None else profiles
    prof = table["beams"].get(str(beam))
    nan = float("nan")
    heading = float(fp.heading_at(ref_lon, ref_lat)) if inside else nan
    height_m = float(
        rs2_satellite_height_m(ref_lat, orbit_direction, table["orbit"]["height_coefficients_m"])
    )
    incidence = elevation = fit_inc = fit_ele = unc_inc = unc_ele = nan
    n_products, extrapolated, anchor = 0, False, "none"
    eps_far = None
    if prof is not None:
        anchor, eps_far = "beam", float(prof["eps_far_deg"])
        n_products = int(prof["n_products"])
        fit_inc, fit_ele = float(prof["rmse_incidence"]), float(prof["rmse_elevation"])
        unc_inc = float(prof.get("lopo_rmse_incidence", nan))
        unc_ele = float(prof.get("lopo_rmse_elevation", nan))
        lo, hi = prof["lat_range"]
        extrapolated = not (
            lo - RS2_EXTRAPOLATION_MARGIN_DEG <= ref_lat <= hi + RS2_EXTRAPOLATION_MARGIN_DEG
        )
    elif catalogue_incidence is not None and not math.isnan(float(catalogue_incidence)):
        anchor, extrapolated = "catalogue", True
        eps_far = _eps_far_from_incidence(
            float(catalogue_incidence) + RS2_CATALOGUE_FAR_EDGE_OFFSET_DEG,
            ref_lat,
            float(fp.heading_deg),
            height_m,
        )
        unc_inc = unc_ele = RS2_CATALOGUE_ANCHOR_UNCERTAINTY_DEG
    if eps_far is not None and inside:
        x = min(max(dfrac, 0.0), 1.0)
        inc, ele = _profile(x, fp.delta_xi, ref_lat, float(fp.heading_deg), height_m, eps_far)
        incidence, elevation = float(inc), float(ele)
    if not inside:  # only reachable with on_outside='nan'
        dfrac = nan
    lo_lat, hi_lat = RS2_VALIDATED_LAT_RANGE_DEG
    validated = lo_lat <= fp.lat0 <= hi_lat
    return RS2Angles(
        beam=str(beam),
        orbit_direction=str(orbit_direction),
        look=str(look),
        ref_lon=float(ref_lon),
        ref_lat=float(ref_lat),
        dfrac=dfrac,
        swath_km=fp.swath_km,
        heading_deg=heading,
        heading_product_deg=fp.heading_deg,
        heading_offset_deg=fp.heading_offset_deg,
        heading_uncertainty_deg=RS2_HEADING_UNCERTAINTY_DEG if validated else nan,
        heading_validated=validated,
        incidence_deg=incidence,
        elevation_deg=elevation,
        incidence_uncertainty_deg=unc_inc,
        elevation_uncertainty_deg=unc_ele,
        calibrated=anchor == "beam",
        anchor=anchor,
        n_products=n_products,
        extrapolated=extrapolated,
        fit_rmse_incidence_deg=fit_inc,
        fit_rmse_elevation_deg=fit_ele,
        satellite_height_km=height_m / 1e3,
    )
