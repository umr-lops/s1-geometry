"""Read a RADARSAT-2 L1 product's annotation.

The file is ``product.xml`` (~90 KB); the imagery (hundreds of MB per polarisation) is never opened.
It holds what is needed for ground truth:

* the geolocation tie-point grid (lon / lat / height on a regular line x pixel grid, 11 x 11),
* the satellite state vectors (ECEF position and velocity, ~8 s apart, 11 per product),
* the antenna pointing (``Right`` / ``Left``), the pass direction and the beam mnemonic,
* the incidence at the near and far edge (``incidenceAngleNearRange`` / ``FarRange``), the
  slant range of the near edge and the satellite height, used here as an independent check of the
  geometric angles, not as truth.

Unlike RCM there is no incidence table: incidence and elevation come from the geometry, satellite
position to ground point, with the satellite position at the zero-Doppler time of each tie point.
The zero-Doppler time is solved from the state vectors (:meth:`L1Annotation.zero_doppler_time`)
instead of trusting the line-time convention, which cost a wrong result once on RCM; the convention
(:meth:`L1Annotation.line_time`) is kept as a cross-check.

This is ground truth for ``scripts/calibrate_rs2_beams.py``; the model itself in
``s1_geometry.rs2`` only ever sees the catalogue footprint.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from xml.etree import ElementTree as ET

import numpy as np

WGS84_A = 6378137.0
WGS84_F = 1.0 / 298.257223563
WGS84_E2 = WGS84_F * (2.0 - WGS84_F)


def _local(tag: str) -> str:
    return tag.split("}")[-1]


def _time(text: str) -> np.datetime64:
    return np.datetime64(text.strip().rstrip("Z"), "ns")


def _seconds(time, origin) -> np.ndarray:
    return (np.asarray(time, dtype="datetime64[ns]") - origin).astype("timedelta64[ns]").astype(
        float
    ) * 1e-9


@dataclass(frozen=True)
class L1Annotation:
    """Annotation of one RS2 L1 product (lengths in m, angles in deg, times datetime64[ns])."""

    name: str
    satellite: str
    beam: str  # beamModeMnemonic, e.g. 'SCWA' (the file name may say 'XXXX')
    acquisition_type: str
    pass_direction: str
    antenna_pointing: str  # 'Right' or 'Left'
    image_id: str
    product_type: str
    polarizations: str
    first_line_time: np.datetime64  # zeroDopplerTimeFirstLine, time of image line 0
    last_line_time: np.datetime64  # zeroDopplerTimeLastLine, time of image line n_lines - 1
    n_lines: int
    n_pixels: int
    pixel_spacing_m: float
    line_spacing_m: float
    line_time_ordering: str
    pixel_time_ordering: str
    tie_lines: np.ndarray  # (nL,)
    tie_pixels: np.ndarray  # (nP,)
    tie_lon: np.ndarray  # (nL, nP), continuous across the dateline
    tie_lat: np.ndarray  # (nL, nP)
    tie_height: np.ndarray  # (nL, nP)
    sv_time: np.ndarray  # (n,) datetime64[ns]
    sv_pos: np.ndarray  # (n, 3) ECEF m
    sv_vel: np.ndarray  # (n, 3) ECEF m/s
    incidence_near_deg: float
    incidence_far_deg: float
    slant_range_near_m: float
    satellite_height_m: float

    def geolocate(self, line, pixel):
        """(lon, lat) in degrees at fractional (line, pixel), bilinear on the tie-point grid."""
        line, pixel = np.broadcast_arrays(np.asarray(line, float), np.asarray(pixel, float))
        i = np.clip(np.searchsorted(self.tie_lines, line) - 1, 0, len(self.tie_lines) - 2)
        j = np.clip(np.searchsorted(self.tie_pixels, pixel) - 1, 0, len(self.tie_pixels) - 2)
        fl = (line - self.tie_lines[i]) / (self.tie_lines[i + 1] - self.tie_lines[i])
        fp = (pixel - self.tie_pixels[j]) / (self.tie_pixels[j + 1] - self.tie_pixels[j])

        def bil(g):
            return (
                (1 - fl) * (1 - fp) * g[i, j]
                + (1 - fl) * fp * g[i, j + 1]
                + fl * (1 - fp) * g[i + 1, j]
                + fl * fp * g[i + 1, j + 1]
            )

        return (bil(self.tie_lon) + 180.0) % 360.0 - 180.0, bil(self.tie_lat)

    def line_time(self, line) -> np.ndarray:
        """Acquisition time of image ``line``: linear between the first and last line times.

        Holds for either ``lineTimeOrdering``: with ``Decreasing`` the last-line time is simply the
        earlier one.  Checked against :meth:`zero_doppler_time` on every product.
        """
        span = (self.last_line_time - self.first_line_time).astype("timedelta64[ns]").astype(float)
        frac = np.asarray(line, float) / max(self.n_lines - 1, 1)
        return self.first_line_time + (frac * span).astype("timedelta64[ns]")

    def satellite_state(self, time) -> tuple[np.ndarray, np.ndarray]:
        """Satellite ECEF position (m) and velocity (m/s) at ``time``, cubic Hermite.

        The vectors are ~8 s apart; linear interpolation would sag by a*dt^2/8 ~ 55 m, the Hermite
        cubic through position and velocity is good to well under a metre.
        """
        x = _seconds(self.sv_time, self.sv_time[0])
        t = _seconds(time, self.sv_time[0])
        i = np.clip(np.searchsorted(x, t) - 1, 0, len(x) - 2)
        h = (x[i + 1] - x[i])[..., None]
        s = ((t - x[i]) / h[..., 0])[..., None]
        p0, p1, v0, v1 = self.sv_pos[i], self.sv_pos[i + 1], self.sv_vel[i], self.sv_vel[i + 1]
        s2, s3 = s * s, s * s * s
        pos = (
            (2 * s3 - 3 * s2 + 1) * p0
            + (s3 - 2 * s2 + s) * h * v0
            + (-2 * s3 + 3 * s2) * p1
            + (s3 - s2) * h * v1
        )
        vel = (
            (6 * s2 - 6 * s) / h * p0
            + (3 * s2 - 4 * s + 1) * v0
            + (-6 * s2 + 6 * s) / h * p1
            + (3 * s2 - 2 * s) * v1
        )
        return pos, vel

    def zero_doppler_time(self, target_ecef, guess=None, iterations: int = 6) -> np.ndarray:
        """Time at which the satellite is abeam of each target (``(P - S(t)) . V(t) = 0``).

        Newton iteration from ``guess`` (default: the scene's middle time) with the range-rate
        derivative approximated by ``-|V|^2``.  No image-line convention enters.
        """
        target = np.asarray(target_ecef, float)
        if guess is None:
            guess = self.first_line_time + (self.last_line_time - self.first_line_time) // 2
        t = np.broadcast_to(np.asarray(guess, dtype="datetime64[ns]"), target.shape[:-1]).copy()
        for _ in range(iterations):
            pos, vel = self.satellite_state(t)
            f = np.sum((target - pos) * vel, axis=-1)
            speed2 = np.sum(vel * vel, axis=-1)
            t = t + ((f / speed2) * 1e9).astype("timedelta64[ns]")
        return t


def read_annotation(product_xml) -> L1Annotation:
    """Parse ``product.xml``."""
    product_xml = Path(product_xml)
    root = ET.parse(product_xml).getroot()

    def find(path: str):
        node = root
        for part in path.split("/"):
            node = next((c for c in node if _local(c.tag) == part), None)
            if node is None:
                raise ValueError(f"{product_xml}: missing <{path}>")
        return node

    def text(path: str) -> str:
        return (find(path).text or "").strip()

    ties = [t for t in root.iter() if _local(t.tag) == "imageTiePoint"]
    rows = []
    for t in ties:
        vals = {_local(e.tag): e.text for e in t.iter() if e.text and e.text.strip()}
        rows.append(
            (
                float(vals["line"]),
                float(vals["pixel"]),
                float(vals["latitude"]),
                float(vals["longitude"]),
                float(vals["height"]),
            )
        )
    tie = np.array(rows)
    lines, pixels = np.unique(tie[:, 0]), np.unique(tie[:, 1])
    if len(lines) * len(pixels) != len(tie):
        raise ValueError(f"{product_xml}: geolocation grid is not rectangular")
    order = np.lexsort((tie[:, 1], tie[:, 0]))
    shape = (len(lines), len(pixels))
    lat = tie[order, 2].reshape(shape)
    lon = tie[order, 3].reshape(shape)
    height = tie[order, 4].reshape(shape)
    lon = (lon - lon[0, 0] + 180.0) % 360.0 - 180.0 + lon[0, 0]  # continuous around the first node

    svs = [e for e in root.iter() if _local(e.tag) == "stateVector"]

    def sv_field(e, name: str) -> str:
        return next(c for c in e if _local(c.tag) == name).text

    sv_time = np.array([_time(sv_field(e, "timeStamp")) for e in svs])
    sv_pos = np.array([[float(sv_field(e, f"{a}Position")) for a in "xyz"] for e in svs])
    sv_vel = np.array([[float(sv_field(e, f"{a}Velocity")) for a in "xyz"] for e in svs])
    order = np.argsort(sv_time)

    proc = "imageGenerationParameters/sarProcessingInformation"
    raster = "imageAttributes/rasterAttributes"
    return L1Annotation(
        name=product_xml.parent.name,
        satellite=text("sourceAttributes/satellite"),
        beam=text("sourceAttributes/beamModeMnemonic"),
        acquisition_type=text("sourceAttributes/radarParameters/acquisitionType"),
        pass_direction=text("sourceAttributes/orbitAndAttitude/orbitInformation/passDirection"),
        antenna_pointing=text("sourceAttributes/radarParameters/antennaPointing"),
        image_id=text("sourceAttributes/imageId"),
        product_type=text("imageGenerationParameters/generalProcessingInformation/productType"),
        polarizations=text("sourceAttributes/radarParameters/polarizations"),
        first_line_time=_time(text(f"{proc}/zeroDopplerTimeFirstLine")),
        last_line_time=_time(text(f"{proc}/zeroDopplerTimeLastLine")),
        n_lines=int(text(f"{raster}/numberOfLines")),
        n_pixels=int(text(f"{raster}/numberOfSamplesPerLine")),
        pixel_spacing_m=float(text(f"{raster}/sampledPixelSpacing")),
        line_spacing_m=float(text(f"{raster}/sampledLineSpacing")),
        line_time_ordering=text(f"{raster}/lineTimeOrdering"),
        pixel_time_ordering=text(f"{raster}/pixelTimeOrdering"),
        tie_lines=lines,
        tie_pixels=pixels,
        tie_lon=lon,
        tie_lat=lat,
        tie_height=height,
        sv_time=sv_time[order],
        sv_pos=sv_pos[order],
        sv_vel=sv_vel[order],
        incidence_near_deg=float(text(f"{proc}/incidenceAngleNearRange")),
        incidence_far_deg=float(text(f"{proc}/incidenceAngleFarRange")),
        slant_range_near_m=float(text(f"{proc}/slantRangeNearEdge")),
        satellite_height_m=float(text(f"{proc}/satelliteHeight")),
    )


def to_ecef(lon, lat, height=0.0) -> np.ndarray:
    """WGS84 geodetic -> ECEF (m)."""
    lon, lat = np.radians(lon), np.radians(lat)
    n = WGS84_A / np.sqrt(1.0 - WGS84_E2 * np.sin(lat) ** 2)
    return np.stack(
        [
            (n + height) * np.cos(lat) * np.cos(lon),
            (n + height) * np.cos(lat) * np.sin(lon),
            (n * (1.0 - WGS84_E2) + height) * np.sin(lat),
        ],
        axis=-1,
    )


def geometric_angles(sat_ecef, lon, lat, height=0.0) -> dict[str, np.ndarray]:
    """Incidence and elevation (deg) of a ground point seen from the satellite (WGS84).

    ``incidence``: angle between the line of sight and the local ellipsoid normal at the target.
    ``elevation_geocentric`` / ``elevation_geodetic``: angle at the satellite between the line of
    sight and nadir, nadir taken as the geocentric (``-r_sat``) or the geodetic (ellipsoid normal
    below the satellite) direction.  The geodetic one is the project convention (it is the one that
    matched the xsar-derived RCM truth).  ``slant_range`` is in m.
    """
    target = to_ecef(lon, lat, height)
    sat = np.broadcast_to(np.asarray(sat_ecef, float), target.shape)
    los = target - sat
    slant = np.linalg.norm(los, axis=-1)
    los = los / slant[..., None]
    lon_r, lat_r = np.radians(lon), np.radians(lat)
    normal = np.stack(
        [np.cos(lat_r) * np.cos(lon_r), np.cos(lat_r) * np.sin(lon_r), np.sin(lat_r)], axis=-1
    )

    def angle(a, b):
        return np.degrees(np.arccos(np.clip(np.sum(a * b, axis=-1), -1.0, 1.0)))

    geocentric_nadir = -sat / np.linalg.norm(sat, axis=-1, keepdims=True)
    # geodetic latitude of the sub-satellite point by fixed-point iteration (a few steps)
    p = np.hypot(sat[..., 0], sat[..., 1])
    sat_lat = np.arctan2(sat[..., 2], p * (1.0 - WGS84_E2))
    for _ in range(6):
        n = WGS84_A / np.sqrt(1.0 - WGS84_E2 * np.sin(sat_lat) ** 2)
        sat_lat = np.arctan2(sat[..., 2] + WGS84_E2 * n * np.sin(sat_lat), p)
    sat_lon = np.arctan2(sat[..., 1], sat[..., 0])
    geodetic_nadir = -np.stack(
        [np.cos(sat_lat) * np.cos(sat_lon), np.cos(sat_lat) * np.sin(sat_lon), np.sin(sat_lat)],
        axis=-1,
    )
    sat_height = p / np.cos(sat_lat) - WGS84_A / np.sqrt(1.0 - WGS84_E2 * np.sin(sat_lat) ** 2)
    return {
        "incidence": angle(-los, normal),
        "elevation_geocentric": angle(los, geocentric_nadir),
        "elevation_geodetic": angle(los, geodetic_nadir),
        "slant_range": slant,
        "sat_height": sat_height,
        "sat_lat": np.degrees(sat_lat),
        "sat_lon": np.degrees(sat_lon),
    }
