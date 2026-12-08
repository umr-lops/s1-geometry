"""Synthetic RCM-like footprints, built from a flight heading so the right answer is known."""

import math

import numpy as np

KM_PER_DEG = 2 * math.pi * 6371.0 / 360.0


def make_rcm_ring(
    lon0,
    lat0,
    heading,
    swath_km=356.0,
    length_km=500.0,
    skew_km=0.0,
    order="ccw",
    start=0,
    wrap=True,
):
    """Four (lon, lat) corners of a right-looking footprint with flight azimuth ``heading``.

    ``skew_km`` shifts the far range line along the flight; ``order`` and ``start`` vary the
    vertex order the way the real catalogue does (CW rings, arbitrary first vertex).
    """
    h = math.radians(heading)
    flight = np.array([math.sin(h), math.cos(h)])
    look = np.array([flight[1], -flight[0]])
    near, far = -swath_km / 2 * look, swath_km / 2 * look + skew_km * flight
    pts = [
        near - length_km / 2 * flight,
        near + length_km / 2 * flight,
        far + length_km / 2 * flight,
        far - length_km / 2 * flight,
    ]
    area = sum(a[0] * b[1] - b[0] * a[1] for a, b in zip(pts, pts[1:] + pts[:1], strict=True))
    if (area > 0) != (order == "ccw"):
        pts = pts[::-1]
    pts = pts[start:] + pts[:start]
    lon = [lon0 + p[0] / (KM_PER_DEG * math.cos(math.radians(lat0))) for p in pts]
    lat = [lat0 + p[1] / KM_PER_DEG for p in pts]
    if wrap:
        lon = [(x + 180.0) % 360.0 - 180.0 for x in lon]
    return np.column_stack([lon, lat])


def offset_point(lon0, lat0, east_km, north_km):
    """(lon, lat) ``east_km`` / ``north_km`` from (lon0, lat0) in the local flat frame."""
    return (
        lon0 + east_km / (KM_PER_DEG * math.cos(math.radians(lat0))),
        lat0 + north_km / KM_PER_DEG,
    )


def ring_to_wkb(ring):
    """Little-endian WKB Polygon with one closed ring, as the EODMS catalogue stores it."""
    import struct

    pts = [*map(tuple, np.asarray(ring, float)), tuple(np.asarray(ring, float)[0])]
    blob = struct.pack("<BIII", 1, 3, 1, len(pts))
    return b"".join([blob, *(struct.pack("<dd", x, y) for x, y in pts)])
