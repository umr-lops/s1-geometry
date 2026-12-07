"""Read an RCM L1 product's annotation.

The files are ``metadata/product.xml`` and ``metadata/calibration/incidenceAngles.xml``.

The imagery (hundreds of MB per polarisation) is never opened.  The annotation is ~1.5 MB and holds
what is needed for ground truth:

* the incidence angle versus range pixel (``incidenceAngles.xml``), identical on every line,
* the geolocation tie-point grid (lon/lat on a regular line x pixel grid),
* the satellite state vectors (ECEF, 1 s apart), from which incidence and elevation are also
  derived geometrically,
* beam, satellite, pass direction and antenna pointing.

This is ground truth for ``scripts/calibrate_rcm_beams.py`` and the check on the profiles; the model
itself in ``s1_geometry.rcm`` only ever sees the catalogue footprint.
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


def _ordering(value: str) -> str:
    if value not in ("Increasing", "Decreasing"):
        raise ValueError(f"unexpected lineTimeOrdering {value!r}")
    return value


@dataclass(frozen=True)
class L1Annotation:
    """Annotation of one RCM L1 product (lengths in m, angles in deg, times datetime64[ns])."""

    name: str
    satellite: str
    beam: str
    pass_direction: str
    antenna_pointing: str
    first_line_time: np.datetime64  # time of image line 0, NOT necessarily the earliest line
    line_spacing_s: float
    line_time_ordering: str  # 'Increasing' or 'Decreasing': time versus image line index
    tie_lines: np.ndarray  # (nL,)
    tie_pixels: np.ndarray  # (nP,)
    tie_lon: np.ndarray  # (nL, nP), continuous across the dateline
    tie_lat: np.ndarray  # (nL, nP)
    sv_time: np.ndarray  # (n,) datetime64[ns]
    sv_pos: np.ndarray  # (n, 3) ECEF m
    inc_pixels: np.ndarray  # (m,) ascending pixel index
    inc_angles: np.ndarray  # (m,) deg
    satellite_height_m: float

    @property
    def n_lines(self) -> int:
        return int(self.tie_lines.max()) + 1

    @property
    def n_pixels(self) -> int:
        return int(self.tie_pixels.max()) + 1

    def incidence_table(self, pixel) -> np.ndarray:
        """Incidence (deg) at range ``pixel`` from the product's own table (linear)."""
        return np.interp(pixel, self.inc_pixels, self.inc_angles)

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
        """Acquisition time of image ``line``.

        With ``lineTimeOrdering = Decreasing`` (seen on products whose image is flipped, e.g. an
        ascending SC50MC) image line 0 is the *latest* in time, so offsets are subtracted.
        """
        sign = 1.0 if self.line_time_ordering == "Increasing" else -1.0
        offset = (np.asarray(line, float) * sign * self.line_spacing_s * 1e9).astype(
            "timedelta64[ns]"
        )
        return self.first_line_time + offset

    def satellite_ecef(self, time) -> np.ndarray:
        """Satellite ECEF position (m) at ``time`` by linear interpolation of the state vectors.

        The vectors are 1 s apart, so the interpolation error is ~1 m (a*dt^2/8 at 7.9e-3 km/s^2).
        """
        t0 = self.sv_time[0]
        x = (self.sv_time - t0).astype("timedelta64[ns]").astype(float) * 1e-9
        t = (np.asarray(time, dtype="datetime64[ns]") - t0).astype("timedelta64[ns]").astype(
            float
        ) * 1e-9
        return np.stack([np.interp(t, x, self.sv_pos[:, k]) for k in range(3)], axis=-1)


def read_annotation(product_xml, incidence_xml=None) -> L1Annotation:
    """Parse ``product.xml`` (and ``calibration/incidenceAngles.xml`` beside it by default)."""
    product_xml = Path(product_xml)
    if incidence_xml is None:
        incidence_xml = product_xml.parent / "calibration" / "incidenceAngles.xml"
    root = ET.parse(product_xml).getroot()

    def text(path: str) -> str:
        node = root
        for part in path.split("/"):
            node = next((c for c in node if _local(c.tag) == part), None)
            if node is None:
                raise ValueError(f"{product_xml}: missing <{path}>")
        return node.text.strip()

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
            )
        )
    tie = np.array(rows)
    lines, pixels = np.unique(tie[:, 0]), np.unique(tie[:, 1])
    if len(lines) * len(pixels) != len(tie):
        raise ValueError(f"{product_xml}: geolocation grid is not rectangular")
    order = np.lexsort((tie[:, 1], tie[:, 0]))
    lat = tie[order, 2].reshape(len(lines), len(pixels))
    lon = tie[order, 3].reshape(len(lines), len(pixels))
    lon = (lon - lon[0, 0] + 180.0) % 360.0 - 180.0 + lon[0, 0]  # continuous around the first node

    svs = [e for e in root.iter() if _local(e.tag) == "stateVector"]
    sv_time = np.array(
        [_time(next(c for c in e if _local(c.tag) == "timeStamp").text) for e in svs]
    )
    sv_pos = np.array(
        [
            [float(next(c for c in e if _local(c.tag) == f"{a}Position").text) for a in "xyz"]
            for e in svs
        ]
    )

    inc = ET.parse(incidence_xml).getroot()
    kids = {
        k: [c for c in inc if _local(c.tag) == k]
        for k in ("pixelFirstAnglesValue", "stepSize", "angles")
    }
    first, step = int(kids["pixelFirstAnglesValue"][0].text), int(kids["stepSize"][0].text)
    angles = np.array([float(a.text) for a in kids["angles"]])
    inc_pixels = first + step * np.arange(len(angles))
    sort = np.argsort(inc_pixels)

    return L1Annotation(
        name=product_xml.parent.parent.name,
        satellite=text("sourceAttributes/satellite"),
        beam=text("sourceAttributes/beamModeMnemonic"),
        pass_direction=text("sourceAttributes/orbitAndAttitude/orbitInformation/passDirection"),
        antenna_pointing=text("sourceAttributes/radarParameters/antennaPointing"),
        first_line_time=_time(
            text("imageGenerationParameters/sarProcessingInformation/zeroDopplerTimeFirstLine")
        ),
        line_spacing_s=float(
            text("imageReferenceAttributes/rasterAttributes/sampledLineSpacingTime")
        ),
        line_time_ordering=_ordering(
            text("imageReferenceAttributes/rasterAttributes/lineTimeOrdering")
        ),
        tie_lines=lines,
        tie_pixels=pixels,
        tie_lon=lon,
        tie_lat=lat,
        sv_time=sv_time,
        sv_pos=sv_pos,
        inc_pixels=inc_pixels[sort].astype(float),
        inc_angles=angles[sort],
        satellite_height_m=float(
            text("imageGenerationParameters/sarProcessingInformation/satelliteHeight")
        ),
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


def geometric_angles(sat_ecef, lon, lat) -> dict[str, np.ndarray]:
    """Incidence and elevation (deg) of a ground point seen from the satellite (WGS84).

    ``incidence``: angle between the line of sight and the local ellipsoid normal at the target.
    ``elevation_geocentric`` / ``elevation_geodetic``: angle at the satellite between the line of
    sight and nadir, nadir taken as the geocentric (``-r_sat``) or the geodetic (ellipsoid normal
    below the satellite) direction.  Which one a product convention uses is checked against the
    xsar-derived truth, not assumed.
    """
    target = to_ecef(lon, lat)
    sat = np.broadcast_to(np.asarray(sat_ecef, float), target.shape)
    los = target - sat
    los /= np.linalg.norm(los, axis=-1, keepdims=True)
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
    return {
        "incidence": angle(-los, normal),
        "elevation_geocentric": angle(los, geocentric_nadir),
        "elevation_geodetic": angle(los, geodetic_nadir),
    }
