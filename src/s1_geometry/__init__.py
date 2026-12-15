"""s1_geometry: geometric quantities from a Sentinel-1 SAR footprint.

The IW **ground heading** as a function of the
reference point and the SAFE footprint (see :mod:`s1_geometry.heading`),
the **incidence / elevation angles** of IW, EW and SM acquisitions from the
SAFE footprint and a reference point (see :mod:`s1_geometry.angles`; the SM
stripmap chain is spec-based and not validated against ESA L2 data), and the
**per-point incidence / elevation / heading** of WV (Wave mode) acquisitions
from the imagette MultiPolygon (see :mod:`s1_geometry.wv`), with the satellite
distance from the metadata-only orbit model (see :mod:`s1_geometry.orbit`):
everything runs from the CDSE OData metadata, no orbit file or SAR data.  The same
footprint-only idea is available for the **RADARSAT Constellation Mission** (RCM): incidence,
elevation and heading from the EODMS catalogue footprint, pass direction and beam (see
:mod:`s1_geometry.rcm`), and for **RADARSAT-2** (see :mod:`s1_geometry.rs2`).
"""

from importlib.metadata import PackageNotFoundError, version

from s1_geometry.angles import (
    MODE_SIGMA,
    R_E_KM,
    R_S_MAX_KM,
    R_S_MIN_KM,
    SM_BEAM_SIGMA,
    S1Angles,
    angle_uncertainty_deg,
    dfrac_of_point,
    estimate_incidence_elevation,
    sar_elevation_angle,
    sar_incidence_angle,
    swath_width_km,
)
from s1_geometry.footprint import (
    ASCENDING,
    DESCENDING,
    DLAT_TURN_THRESHOLD_DEG,
    TURNING,
    as_multipolygon,
    load_sar_polygons,
    merge_antimeridian_splits,
    orbit_direction_from_ring,
    parse_wkt,
    point_in_polygon,
    polygon_index_for_point,
    ring_to_geojson,
)
from s1_geometry.geometry import S1Geometry, estimate_geometry
from s1_geometry.heading import (
    HEADING_FIT_CUTOFF_ABS_LAT,
    TURN_HEADING_DEG,
    TURNING_LATITUDES,
    heading_from_lat,
    sar_ground_heading,
    sar_ground_heading_uncertainty,
    sar_heading_and_uncertainty,
)
from s1_geometry.orbit import R_S_ORBIT_MAX_KM, R_S_ORBIT_MIN_KM, satellite_radius_km
from s1_geometry.rcm import (
    RCM_HEADING_UNCERTAINTY_DEG,
    RCM_HEADING_VALIDATED_LAT_DEG,
    RCMAngles,
    RCMFootprint,
    estimate_rcm_angles,
    load_rcm_profiles,
    rcm_expected_heading_deg,
    rcm_footprint,
)
from s1_geometry.rs2 import (
    RS2_HEADING_UNCERTAINTY_DEG,
    RS2Angles,
    RS2Footprint,
    estimate_rs2_angles,
    load_rs2_beams,
    rs2_footprint,
    rs2_satellite_height_m,
)
from s1_geometry.wv import (
    WV_THETA_DOC,
    S1WVAngles,
    estimate_wv_angles,
    wv_footprint_from_imagettes,
    wv_theta_deg,
)

try:
    __version__ = version("s1-geometry")
except PackageNotFoundError:  # running from a source tree without install
    __version__ = "0+unknown"

__all__ = [
    "ASCENDING",
    "DESCENDING",
    "DLAT_TURN_THRESHOLD_DEG",
    "HEADING_FIT_CUTOFF_ABS_LAT",
    "MODE_SIGMA",
    "R_E_KM",
    "R_S_MAX_KM",
    "R_S_MIN_KM",
    "R_S_ORBIT_MAX_KM",
    "R_S_ORBIT_MIN_KM",
    "RCMAngles",
    "RCMFootprint",
    "RCM_HEADING_UNCERTAINTY_DEG",
    "RCM_HEADING_VALIDATED_LAT_DEG",
    "RS2Angles",
    "RS2Footprint",
    "RS2_HEADING_UNCERTAINTY_DEG",
    "S1Angles",
    "S1Geometry",
    "S1WVAngles",
    "SM_BEAM_SIGMA",
    "TURNING",
    "TURN_HEADING_DEG",
    "TURNING_LATITUDES",
    "WV_THETA_DOC",
    "__version__",
    "as_multipolygon",
    "dfrac_of_point",
    "estimate_geometry",
    "estimate_incidence_elevation",
    "estimate_rcm_angles",
    "estimate_rs2_angles",
    "angle_uncertainty_deg",
    "estimate_wv_angles",
    "heading_from_lat",
    "load_rcm_profiles",
    "load_rs2_beams",
    "load_sar_polygons",
    "merge_antimeridian_splits",
    "orbit_direction_from_ring",
    "parse_wkt",
    "point_in_polygon",
    "polygon_index_for_point",
    "rcm_expected_heading_deg",
    "rcm_footprint",
    "rs2_footprint",
    "rs2_satellite_height_m",
    "ring_to_geojson",
    "sar_elevation_angle",
    "sar_ground_heading",
    "sar_ground_heading_uncertainty",
    "sar_heading_and_uncertainty",
    "sar_incidence_angle",
    "satellite_radius_km",
    "swath_width_km",
    "wv_footprint_from_imagettes",
    "wv_theta_deg",
]
