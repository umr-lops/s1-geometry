"""Generic estimation entry point for Sentinel-1 SAR footprint geometry.

New geometric quantities (incidence angle, elevation angle, ...) are added
to the :class:`S1Geometry` dataclass and computed by
:func:`estimate_geometry`; shared footprint handling stays in
:mod:`s1_geometry.footprint`, the incidence / elevation estimation in
:mod:`s1_geometry.angles`.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

from s1_geometry.angles import estimate_incidence_elevation
from s1_geometry.footprint import (
    ASCENDING,
    DESCENDING,
    _as_point_array,
    orbit_direction_from_ring,
)
from s1_geometry.heading import heading_from_lat, sar_ground_heading_uncertainty
from s1_geometry.rcm import estimate_rcm_angles, rcm_footprint
from s1_geometry.rs2 import estimate_rs2_angles, rs2_footprint
from s1_geometry.wv import WV_HEADING_UNCERTAINTY_DEG, estimate_wv_angles


@dataclass(frozen=True)
class S1Geometry:
    """Geometric quantities estimated from a Sentinel-1 SAFE footprint.

    Attributes
    ----------
    orbit_direction:
        ``"ascending" | "descending" | "turning"`` (from the footprint).
    ref_lat:
        Reference latitude (deg) at which the heading was evaluated.
    heading_deg:
        Ground heading (deg, clockwise from geographic North) at
        :attr:`ref_lat` (the IW model; a documented extrapolation for EW).
    heading_uncertainty_deg:
        Latitude- and hemisphere-dependent heading uncertainty (deg); users
        decide instead of rejecting high-latitude acquisitions.
    mode:
        Imaging mode (``"IW"``, ``"EW"``, ``"SM"``, ``"WV"``, ``"RCM"`` or ``"RS2"``) when the
        incidence / elevation angles were estimated, otherwise ``None``.  For
        ``"RCM"`` (RADARSAT Constellation Mission, see :mod:`s1_geometry.rcm`) the
        heading is the RCM footprint heading at the reference point, its uncertainty
        is ``NaN`` above 57 deg of latitude (not validated) and :attr:`beam` is the
        catalogue ``beamMnemonic``.  ``"RS2"`` (RADARSAT-2, see :mod:`s1_geometry.rs2`) is the
        same with the catalogue ``position`` as beam and the antenna side as an input.  For
        ``"WV"`` the heading is the WV track model of :mod:`s1_geometry.wv`
        (not the IW latitude polynomial) and its uncertainty is
        :data:`~s1_geometry.wv.WV_HEADING_UNCERTAINTY_DEG` (0.4 deg, the
        p95 error of the worst product of the S1A / S1C / S1D validation).
    beam:
        SM beam (``"S1".."S6"``) when :attr:`mode` is ``"SM"``, the RCM
        ``beamMnemonic`` (e.g. ``"SC50MA"``) when it is ``"RCM"``, the RS2 ``position`` (e.g.
        ``"SCWA"``) when it is ``"RS2"``, otherwise
        ``None``.  The SM chain is spec-based and not validated against ESA
        L2 data (no SM L2 products in the archive).
    incidence_deg:
        Incidence angle (deg, from the local vertical) at the reference
        point, or ``None`` when :attr:`mode` is ``None``.
    elevation_deg:
        Radar elevation angle at the reference point (the ESA L2 OCN
        ``*ElevationAngle`` convention: the angle at the satellite between
        nadir and the line of sight, equal to the off-nadir angle), or
        ``None`` when :attr:`mode` is ``None``.
    subswath:
        WV subswath (1 or 2) of the reference point when :attr:`mode` is
        ``"WV"``, otherwise ``None``.
    r_s_km:
        Satellite geocentric distance (km) used for the angles (IW / EW: the
        footprint-width inversion; WV: the given or orbit-model value), or
        ``None`` when :attr:`mode` is ``None``.
    coarse, r_s_offset_km:
        IW / EW with ``coarse=True``: whether the angles are a coarse estimate
        and how far (km) the footprint-equivalent satellite distance was
        outside the documented band (see
        :func:`~s1_geometry.angles.estimate_incidence_elevation`).
    incidence_uncertainty_deg, elevation_uncertainty_deg:
        IW / EW / SM: empirical uncertainty (deg) of the angles (see
        :func:`~s1_geometry.angles.angle_uncertainty_deg`); RCM: the
        leave-one-product-out RMSE of the beam (``NaN`` for a beam with fewer
        than 5 truth products); ``None`` otherwise.
    calibrated, extrapolated:
        RCM / RS2: whether the beam is calibrated (the angles are ``None`` otherwise, for RS2
        unless ``catalogue_incidence`` was given) and whether the point lies more than 10 deg of
        latitude outside the calibration data of that beam.
    """

    orbit_direction: str
    ref_lat: float
    heading_deg: float
    heading_uncertainty_deg: float
    mode: str | None = None
    beam: str | None = None
    incidence_deg: float | None = None
    elevation_deg: float | None = None
    subswath: int | None = None
    r_s_km: float | None = None
    coarse: bool = False
    r_s_offset_km: float = 0.0
    incidence_uncertainty_deg: float | None = None
    elevation_uncertainty_deg: float | None = None
    calibrated: bool | None = None
    extrapolated: bool | None = None


def _estimate_rcm_geometry(sar_polygon, ref_lon, ref_lat, beam, orbit_direction, on_outside):
    """The RCM branch of :func:`estimate_geometry` (one reference point)."""
    if beam is None or orbit_direction is None:
        raise ValueError(
            "mode='RCM' needs beam (the catalogue beamMnemonic) and orbit_direction "
            "(the catalogue orbitDirection)")
    if (ref_lon is None) != (ref_lat is None):
        raise ValueError("ref_lon and ref_lat must be given together")
    if ref_lon is None:  # the footprint centre (longitudes unwrapped around it, WKB accepted)
        frame = rcm_footprint(sar_polygon, orbit_direction).frame
        ref_lat, ref_lon = frame.lat0, (frame.lon0 + 180.0) % 360.0 - 180.0
    res = estimate_rcm_angles(sar_polygon, ref_lon, ref_lat, orbit_direction, beam,
                              on_outside=on_outside)

    def none_if_nan(value: float) -> float | None:
        return None if math.isnan(value) else value

    return S1Geometry(
        orbit_direction=str(orbit_direction).strip().lower(),
        ref_lat=float(ref_lat),
        heading_deg=res.heading_deg,
        heading_uncertainty_deg=res.heading_uncertainty_deg,
        mode="RCM",
        beam=res.beam,
        incidence_deg=none_if_nan(res.incidence_deg),
        elevation_deg=none_if_nan(res.elevation_deg),
        incidence_uncertainty_deg=res.incidence_uncertainty_deg,
        elevation_uncertainty_deg=res.elevation_uncertainty_deg,
        calibrated=res.calibrated,
        extrapolated=res.extrapolated,
    )


def _estimate_rs2_geometry(
    sar_polygon, ref_lon, ref_lat, beam, orbit_direction, look, catalogue_incidence, on_outside
):
    """The RS2 branch of :func:`estimate_geometry` (one reference point)."""
    if beam is None or orbit_direction is None:
        raise ValueError(
            "mode='RS2' needs beam (the catalogue position) and orbit_direction "
            "(the catalogue orbitDirection)")
    if (ref_lon is None) != (ref_lat is None):
        raise ValueError("ref_lon and ref_lat must be given together")
    look = "Right" if look is None else look
    if ref_lon is None:  # the footprint centre
        fp = rs2_footprint(sar_polygon, orbit_direction, look)
        ref_lat, ref_lon = fp.lat0, fp.lon0
    res = estimate_rs2_angles(sar_polygon, ref_lon, ref_lat, orbit_direction, beam, look,
                              catalogue_incidence=catalogue_incidence, on_outside=on_outside)

    def none_if_nan(value: float) -> float | None:
        return None if math.isnan(value) else value

    return S1Geometry(
        orbit_direction=str(orbit_direction).strip().lower(),
        ref_lat=float(ref_lat),
        heading_deg=res.heading_deg,
        heading_uncertainty_deg=res.heading_uncertainty_deg,
        mode="RS2",
        beam=res.beam,
        incidence_deg=none_if_nan(res.incidence_deg),
        elevation_deg=none_if_nan(res.elevation_deg),
        incidence_uncertainty_deg=res.incidence_uncertainty_deg,
        elevation_uncertainty_deg=res.elevation_uncertainty_deg,
        calibrated=res.calibrated,
        extrapolated=res.extrapolated,
    )


def _estimate_wv_geometry(sar_polygon, ref_lon, ref_lat, r_s_km, orbit_direction):
    """The WV branch of :func:`estimate_geometry` (one reference point)."""
    if ref_lon is None or ref_lat is None:
        raise ValueError("mode='WV' needs ref_lon and ref_lat (a point inside an imagette)")
    wv = estimate_wv_angles(sar_polygon, r_s_km, ref_lon, ref_lat,
                            orbit_direction=orbit_direction)
    heading = float(wv.heading_deg[0])
    # pass direction of the reference point from its heading (northbound
    # flight = ascending); the WV track model already handles the turn
    orbit = ASCENDING if math.cos(math.radians(heading)) >= 0.0 else DESCENDING
    return S1Geometry(
        orbit_direction=orbit,
        ref_lat=float(ref_lat),
        heading_deg=heading,
        heading_uncertainty_deg=WV_HEADING_UNCERTAINTY_DEG,
        mode="WV",
        incidence_deg=float(wv.incidence_deg[0]),
        elevation_deg=float(wv.elevation_deg[0]),
        subswath=int(wv.subswath[0]),
        r_s_km=float(wv.r_s_km),
    )


def estimate_geometry(
    sar_polygon,
    ref_lat: float | None = None,
    mode: str | None = None,
    ref_lon: float | None = None,
    beam: str | None = None,
    *,
    r_s_km: float | None = None,
    orbit_direction: str | None = None,
    coarse: bool = False,
    on_outside: str = "raise",
    look: str | None = None,
    catalogue_incidence: float | None = None,
) -> S1Geometry:
    """Estimate the geometric quantities of a Sentinel-1 acquisition.

    Parameters
    ----------
    sar_polygon:
        The SAFE footprint: a sequence of (lon, lat) vertices, a GeoJSON
        Polygon string (the CDSE ``GeoFootprint`` column), a GeoJSON
        Polygon dict (the matchup STAC item representation) or a WKT string
        (the CDSE OData ``Footprint``).  For ``mode="WV"`` it is the product
        MultiPolygon (one ring per imagette).
    ref_lat:
        Reference latitude (deg) at which the heading is evaluated. Defaults
        to the mean latitude of the 4 footprint vertices.
    mode:
        Imaging mode, ``"IW"``, ``"EW"``, ``"SM"``, ``"WV"``, ``"RCM"`` or ``"RS2"``.  When given,
        the incidence and elevation angles are estimated at the reference
        point; for IW / EW / SM the heading fields remain the IW model (a
        documented extrapolation for EW / SM), for WV they come from the WV
        track model (see :func:`~s1_geometry.wv.estimate_wv_angles`).
    ref_lon:
        Reference longitude (deg) of the point at which the incidence /
        elevation angles are evaluated.  Must be given together with
        ``ref_lat``; when both are omitted and ``mode`` is given, the
        footprint center (mean of the 4 vertices) is used.
    beam:
        SM beam (``"S1"`` to ``"S6"``, default ``"S3"``), used only when
        ``mode="SM"``.  The SM chain is spec-based (documented off-nadir
        bands) and not validated against ESA L2 data.  For ``mode="RCM"`` it
        is the catalogue ``beamMnemonic`` (``"SC50MA"``, ``"SCLNB"``, ...), required.
    coarse:
        IW / EW only: return coarse angles for a footprint whose width is just
        outside the documented band instead of raising (see
        :func:`~s1_geometry.angles.estimate_incidence_elevation`).
    r_s_km, orbit_direction:
        ``mode="WV"`` only: the satellite geocentric distance (km) and the
        pass direction; both default to the metadata-only orbit model (see
        :func:`~s1_geometry.orbit.satellite_radius_km`).  ``mode="RCM"``: the
        pass direction (``"Ascending"`` / ``"Descending"``, the catalogue
        ``orbitDirection``) is required and is never guessed from the ring.
    look, catalogue_incidence:
        ``mode="RS2"`` only: the antenna side (the catalogue ``lookOrientation``, ``"Right"`` by
        default; RADARSAT-2 also looks left) and, optionally, the catalogue ``incidenceAngle``
        standing in for a beam that has no constant of its own (flagged ``calibrated=False``,
        see :func:`~s1_geometry.rs2.estimate_rs2_angles`).  ``beam`` is the catalogue ``position``.
    on_outside:
        ``mode="RCM"`` / ``"RS2"`` only: ``"raise"`` (default) or ``"nan"`` for a reference
        point outside the footprint (the heading is then NaN and the angles
        ``None``).

    Raises
    ------
    ValueError
        If exactly one of ``ref_lon`` / ``ref_lat`` is given, the mode is
        unknown, or the footprint width does not invert to an orbit altitude
        in the documented band (see
        :func:`~s1_geometry.angles.estimate_incidence_elevation`).
    """
    if mode is not None and str(mode).upper() == "WV":
        return _estimate_wv_geometry(sar_polygon, ref_lon, ref_lat, r_s_km, orbit_direction)
    if mode is not None and str(mode).upper() == "RS2":
        return _estimate_rs2_geometry(
            sar_polygon, ref_lon, ref_lat, beam, orbit_direction, look, catalogue_incidence,
            on_outside)
    if mode is not None and str(mode).upper() == "RCM":
        return _estimate_rcm_geometry(
            sar_polygon, ref_lon, ref_lat, beam, orbit_direction, on_outside)
    corners = _as_point_array(sar_polygon)[:4]
    if mode is not None and (ref_lon is None) != (ref_lat is None):
        raise ValueError("ref_lon and ref_lat must be given together")
    if ref_lat is None:
        ref_lat = float(corners[:, 1].mean())
    if mode is not None and ref_lon is None:
        ref_lon = float(corners[:, 0].mean())
    orbit = orbit_direction_from_ring(sar_polygon)
    geometry = S1Geometry(
        orbit_direction=orbit,
        ref_lat=float(ref_lat),
        heading_deg=heading_from_lat(ref_lat, orbit),
        heading_uncertainty_deg=sar_ground_heading_uncertainty(ref_lat),
    )
    if mode is None:
        return geometry
    angles = estimate_incidence_elevation(
        sar_polygon, ref_lon, ref_lat, mode, beam, coarse=coarse)
    return S1Geometry(
        orbit_direction=orbit,
        ref_lat=float(ref_lat),
        heading_deg=geometry.heading_deg,
        heading_uncertainty_deg=geometry.heading_uncertainty_deg,
        mode=angles.mode,
        beam=angles.beam,
        incidence_deg=angles.incidence_deg,
        elevation_deg=angles.elevation_deg,
        r_s_km=angles.r_s_km,
        coarse=angles.coarse,
        r_s_offset_km=angles.r_s_offset_km,
        incidence_uncertainty_deg=angles.incidence_uncertainty_deg,
        elevation_uncertainty_deg=angles.elevation_uncertainty_deg,
    )
