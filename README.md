# s1-geometry

[![CI](https://github.com/umr-lops/s1-geometry/actions/workflows/ci.yml/badge.svg)](https://github.com/umr-lops/s1-geometry/actions/workflows/ci.yml)
[![Docs](https://readthedocs.org/projects/s1-geometry/badge/?version=latest)](https://s1-geometry.readthedocs.io)
[![PyPI](https://img.shields.io/pypi/v/s1-geometry.svg)](https://pypi.org/project/s1-geometry/)
[![Python](https://img.shields.io/pypi/pyversions/s1-geometry.svg)](https://pypi.org/project/s1-geometry/)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24395550.svg)](https://doi.org/10.5281/zenodo.24395550)
[![Ruff](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/astral-sh/ruff/main/assets/badge/v2.json)](https://github.com/astral-sh/ruff)

Tool to estimate geometric quantities (such as incidence, elevation or
ground heading angle) from a Sentinel-1 SAR footprint, **from the catalogue
metadata only** (e.g. the CDSE OData `Footprint`): no SAR data, no orbit
file.

It provides:

- the **IW ground heading** as a function of the reference point and the
  SAFE footprint polygon, with a latitude-dependent uncertainty;
- the **incidence / elevation angles** of IW, EW (validated) and SM
  (spec-based) acquisitions at a reference point;
- the **WV (Wave mode) incidence / elevation / heading** at reference points,
  from the product footprint (one ring per imagette) and a metadata-only model
  of the satellite distance;
- the **RCM (RADARSAT Constellation Mission) incidence / elevation / heading**
  from the EODMS catalogue footprint, the pass direction and the beam
  mnemonic, with per-beam calibrated profiles (see below);
- the **RS2 (RADARSAT-2) incidence / elevation / heading** from the EODMS
  catalogue footprint, the pass direction, the antenna side and the beam
  (ScanSAR beams only are calibrated, see below).

## Install

```bash
# from PyPI
python -m pip install s1-geometry

# from a checkout (editable)
python -m pip install -e .

# optional: CDSE daily-Parquet footprint indexer (load_sar_polygons)
python -m pip install -e '.[parquet]'
```

Python >= 3.11 is required; the only hard dependency is `numpy` (`pandas` for the
table helper and the Parquet indexer, via the `parquet` extra).

## Usage

### Python

The generic entry point estimates every available geometric quantity from
the SAFE footprint:

```python
from s1_geometry import estimate_geometry

# sar_polygon: the CDSE GeoFootprint — a (lon, lat) vertex sequence,
# a GeoJSON Polygon string, or a GeoJSON Polygon dict (STAC geometry)
result = estimate_geometry(sar_polygon, ref_lat=36.592652)

result.orbit_direction          # "ascending" | "descending" | "turning"
result.ref_lat                  # reference latitude (deg)
result.heading_deg              # ground heading (deg, clockwise from North)
result.heading_uncertainty_deg  # latitude-dependent uncertainty (deg)
```

When `ref_lat` is omitted it defaults to the mean latitude of the footprint
vertices. Catalogue-oriented named functions are also exported (this is the
function behind the SOBA `sar_ground_heading` column):

```python
from s1_geometry import (
    sar_ground_heading,                 # heading (deg) at ref_lat
    sar_ground_heading_uncertainty,     # U(lat) (deg), per hemisphere
    sar_heading_and_uncertainty,        # (heading, U) at once
    orbit_direction_from_ring,          # pass direction (flight rule)
)
```

The incidence / elevation angles of an IW or EW acquisition are estimated at
a reference point from the SAFE footprint and the imaging mode:

```python
from s1_geometry import estimate_incidence_elevation

# sar_polygon as above; mode "IW" (default) or "EW"
angles = estimate_incidence_elevation(sar_polygon, ref_lon=10.5, ref_lat=36.59, mode="IW")

angles.mode             # "IW" | "EW"
angles.dfrac            # 0 = near range line, 1 = far range line
angles.swath_width_km   # across-track ground width of the footprint (km)
angles.r_s_km           # inverted satellite geocentric distance (km)
angles.incidence_deg    # incidence angle from the local vertical (deg)
angles.elevation_deg    # radar elevation angle = off-nadir angle (deg, ESA OCN convention)
```

The same quantities are available on the generic entry point
(`estimate_geometry(sar_polygon, ref_lon=10.5, ref_lat=36.59, mode="IW")`)
and through the catalogue-oriented functions `sar_incidence_angle(...)` /
`sar_elevation_angle(...)` (the functions behind the `sar_incidence_angle` /
`sar_elevation_angle` columns).

#### WV (Wave mode), from the OData metadata only

The WV product footprint (the CDSE OData `Footprint` WKT, or the
`GeoFootprint` GeoJSON) is a MultiPolygon with one small ring per imagette,
in time order. The satellite geocentric distance comes from a metadata-only
orbit model (`satellite_radius_km(lat, orbit_direction)`, 0.1 km accuracy
against the POEORB state vectors of S1A/S1C/S1D), so nothing else is needed:

```python
from s1_geometry import estimate_geometry, estimate_wv_angles

geo = estimate_geometry(odata_footprint, ref_lon=-76.7, ref_lat=-29.3, mode="WV")
geo.incidence_deg, geo.elevation_deg, geo.heading_deg, geo.subswath, geo.r_s_km

wv = estimate_wv_angles(odata_footprint, None, lons, lats)  # vectorised, per point
```

Add the columns to a table of reference points (one row per point, the
product footprint in a column):

```python
import pandas as pd
from s1_geometry.table import add_wv_angle_columns

df = add_wv_angle_columns(pd.read_parquet("wv.parquet"),
                          footprint="Footprint", lon="ref_lon", lat="ref_lat")
# + sar_incidence_angle, sar_elevation_angle, sar_ground_heading, sar_wv_subswath
```

A **single imagette polygon is not enough** (the two subswath chains of the
product locate the track plane): pass the product footprint (at least 4
imagettes), with the rings **in time order** — the CDSE `Footprint` /
`GeoFootprint`, not the re-ordered `geometry` column of the daily Parquets
(it is detected and rejected). Imagettes split at the antimeridian are
re-joined.

The reference point must lie **inside the SAFE footprint** (the 4-vertex
parallelogram, boundary included).  If it is outside,
`estimate_incidence_elevation` raises a `ValueError` ("outside the SAFE
footprint") instead of returning an extrapolated, meaningless value.

#### RCM (RADARSAT Constellation Mission), from the EODMS catalogue

An RCM product footprint is a 4-corner polygon (EODMS `geometry`, WKB bytes
or any of the formats above). Unlike Sentinel-1, the pass direction
(`orbitDirection`) and the beam (`beamMnemonic`) are **inputs**: the pass
direction is never guessed from the ring, and the catalogue `incidenceAngle`
(one value per beam *mode*, up to 33 deg off) is not used.

```python
from s1_geometry import estimate_geometry

geo = estimate_geometry(row.geometry, mode="RCM", beam=row.beamMnemonic,
                        orbit_direction=row.orbitDirection)   # footprint centre
geo = estimate_geometry(row.geometry, ref_lon=-10.2, ref_lat=19.4, mode="RCM",
                        beam="SC50MA", orbit_direction="Ascending")

geo.incidence_deg, geo.elevation_deg, geo.heading_deg
geo.calibrated      # False: no profile for this beam (angles are None, heading is kept)
geo.extrapolated    # True: the point is >10 deg of latitude outside the beam's calibration
```

`estimate_rcm_angles` returns everything (`RCMAngles`: `dfrac`, the product
heading, the per-beam leave-one-product-out uncertainties, `n_products`,
`heading_validated`, ...). `on_outside="nan"` gives NaN instead of raising
for a point beyond the swath. For a whole EODMS table:

```python
from s1_geometry.table import add_rcm_angle_columns

df = add_rcm_angle_columns(df)   # geometry / orbitDirection / beamMnemonic columns
# + sar_incidence_angle, sar_elevation_angle, sar_ground_heading, rcm_product_heading,
#   rcm_heading_offset, rcm_dfrac, rcm_angles_calibrated, rcm_n_products, rcm_extrapolated
```

Pass `lon="ref_lon", lat="ref_lat"` to evaluate at a reference point other
than the footprint centre (`sar_ground_heading` then follows the meridian
convergence across the swath; `rcm_product_heading` is the footprint's own).

#### RS2 (RADARSAT-2), from the EODMS catalogue

Same inputs as RCM plus the antenna side: `orbitDirection`, `position` (the
beam) and `lookOrientation` (`Left` on 2.5 % of the catalogue, so near and far
are not always on the same side). The catalogue `incidenceAngle` is one
integer per beam (the design far-edge value, about 0.55 deg under the real
one on ScanSAR) and is **not** used unless asked for.

```python
geo = estimate_geometry(row.geometry, mode="RS2", beam=row.position,
                        orbit_direction=row.orbitDirection, look=row.lookOrientation)
geo.calibrated      # False: the beam has no measured constant (angles are None)

# opt-in estimate for any other beam, flagged and less accurate:
geo = estimate_geometry(row.geometry, mode="RS2", beam=row.position,
                        orbit_direction=row.orbitDirection, look=row.lookOrientation,
                        catalogue_incidence=row.incidenceAngle)

from s1_geometry.table import add_rs2_angle_columns
df = add_rs2_angle_columns(df)   # geometry / orbitDirection / position / lookOrientation
# + sar_incidence_angle, sar_elevation_angle, sar_ground_heading, rs2_product_heading,
#   rs2_heading_offset, rs2_dfrac, rs2_angles_calibrated, rs2_anchor, rs2_n_products,
#   rs2_extrapolated
```

`estimate_rs2_angles` returns everything (`RS2Angles`, including `anchor`:
`"beam"`, `"catalogue"` or `"none"`, and the satellite height used).

### CLI

```bash
s1-geometry heading footprint.geojson --lat 36.59
s1-geometry heading '{"type": "Polygon", "coordinates": [[...]]}' --lat 36.59 --json
s1-geometry angles footprint.geojson --lon 10.5 --lat 36.59 --mode IW
s1-geometry angles footprint.geojson --lon 10.5 --lat 36.59 --json
s1-geometry wv "geography'SRID=4326;MULTIPOLYGON (((...)), ...)'" --lon -76.7 --lat -29.3
s1-geometry rcm footprint.geojson --orbit Ascending --beam SC50MA --lon -10.2 --lat 19.4 --json
s1-geometry rs2 footprint.geojson --orbit Descending --beam SCWA --look Right --json
```

The polygon argument is a GeoJSON file path or an inline JSON string: a
GeoJSON Polygon object, a GeoJSON Feature, or a bare ring of [lon, lat]
vertices; `--json` prints a machine-readable result.

Runnable examples: [`examples/heading_from_footprint.py`](examples/heading_from_footprint.py)
and [`examples/incidence_elevation_end2end.py`](examples/incidence_elevation_end2end.py)
(the end-to-end script turns a Parquet of footprints + reference positions
into a Parquet with the `sar_incidence_angle` / `sar_elevation_angle` columns;
a bundled 10-row sample lives in `examples/data/`).

## The model

A plain-English explanation of the inputs, the models, their calibration and
their accuracy, with figures, is on the
[*How it works*](https://s1-geometry.readthedocs.io/en/latest/methodology.html)
page; the comparison with the ESA L2 OCN products is on the
[validation](https://s1-geometry.readthedocs.io/en/latest/certification.html)
page.

The heading of an IW acquisition depends almost only on the latitude and the
orbit direction; the four satellites agree within a fraction of a degree, so
two pooled degree-4 polynomials (ascending / descending) describe the whole
constellation. Beyond |lat| = 70 deg the polynomials extrapolate and the
uncertainty model carries the extra error.

The **orbit direction** is the *pass* (flight) direction derived from the
footprint, not the orbit branch: a northbound pass is `ascending`, a
southbound pass `descending`. The flight runs along the burst (along-track)
edges of the 4-vertex SAFE parallelogram, which are the *shorter* opposite-
edge family for IW. The rule is order-robust: it handles both the standard
CDSE `GeoFootprint` vertex order (counter-clockwise) and the clockwise ring
copied from the CDSE product page, and reduces to the historical
`dlat = lat(v[1]) - lat(v[0])` rule for the standard order. The pass is
**turning** (polar turnaround, near-due-west heading of 270 deg) when the
flight's north component is below 0.3 deg in magnitude.

The **uncertainty** is per hemisphere: the p95 of the fit error binned by
|lat| (degree-4 for |lat| <= 70, piecewise-linear beyond, clamped at the
measured turning latitudes 84.5 N / 77.5 S). It grows with latitude so that
users can decide for themselves instead of rejecting high-latitude
acquisitions.

The **incidence / elevation angles** combine two consistent models (verified
against the ESA / SentiWiki documented angles to <= 0.07 deg):

* **Constant slant range** (the CDSE catalogue footprint): the across-track
  ground width W of the 4-vertex ring is a monotonic function of the
  satellite geocentric distance R_s; the catalogue polygon is computed with
  the mean Earth radius (6371 km), so inverting W -> R_s (bisection)
  gives a footprint-equivalent satellite distance from the footprint alone,
  with no orbit file (within ~9 km of the true distance). In the standard CDSE vertex order (GRDH/GRDM/SLC/OCN) the range lines
  are the v0-v1 (far) and v2-v3 (near) edges, ascending and descending alike;
  rings with a rotated vertex order (e.g. ETA) fall back to the other edge
  pair when the standard width does not invert to a valid orbit altitude.
* **Off-nadir** (the actual radar steering): with R_s, the WGS84 geocentric
  radius R_e of the reference point and the off-nadir angle sigma (the linear
  roll law between the documented min / max-altitude values per sub-swath),
  the geocentric incidence is the closed form
  `theta_c = asin[(R_s/R_e) * sin(sigma)]`; the local (ellipsoid-normal)
  incidence adds the deflection of the vertical (max ~0.19 deg near
  |lat| = 45 deg). The returned elevation is the radar elevation angle of
  the ESA L2 OCN `*ElevationAngle` convention (the angle at the satellite
  between nadir and the line of sight, i.e. the off-nadir angle sigma), not
  `90 deg - incidence`.

The reference point selects sigma through its across-track position
`dfrac` (0 = near range line, 1 = far range line). Full-swath footprints are
the supported case; a partial-swath EW footprint whose width does not invert
to an orbit altitude in the documented 697.6-725.8 km band raises
`ValueError`.

## Validation

Fitted on 13 consecutive days of S1 IW OCN OWI data from all four satellites
(11107 products, 44428 grid corners; fit window |lat| <= 70 deg, headings
wrapped to the per-orbit median): ascending n = 4739 residual std 0.30 deg
(p95 0.64), descending n = 5104 residual std 0.32 deg (p95 0.65).

Against the measured OWI heading of the 11107 products: mean |error|
0.749 deg, median 0.139 deg, p95 2.90 deg; **98.88 % of the headings fall
within the returned U(lat)** and 99.96 % within 2 U(lat). In the fitted
window |lat| <= 70 deg the mean error is 0.14-0.25 deg per latitude band and
the p95 stays below 1.19 deg.

The orbit-direction rule was validated against the `orbitDirection`
attribute of 66243 CDSE IW/EW rings (13 daily v2 Parquets,
2026-11-01..13): **IW 99.70 % and EW 92.05 %** (both unchanged by the
order-robust rule), **ETA 97.82 %** (the historical dlat rule gave 55.66 %,
because ETA rings use a rotated vertex order). The remaining EW errors are
the pre-existing high-latitude ones. The flight direction is two-valued from
the ring alone (the near/far and start/end corners are unlabeled, a Z2
symmetry): the rule resolves it for the two documented vertex orders
(standard CDSE and product-page); a fully reversed ring may be
misclassified.

The angle model was validated on 66243 CDSE IW/EW rings: **98.9 % (IW) and
90.8 % (EW) of the products invert an orbit altitude in the documented
697.6-725.8 km band**; the off-nadir model reproduces the documented
per-sub-swath angles to <= 0.07 deg, and the full chain (ring -> W -> R_s ->
incidence) is simulated to <= 0.11 deg (IW) and <= 0.05 deg (EW) maximum
error.

The **WV satellite distance** model (`s1_geometry.orbit`) is fitted on 37444
POEORB state vectors (S1A 2026-06-29, S1C 2025-12-10, S1D 2026-05-11 and
2026-10-29; `scripts/calibrate_orbit_radius.py`, public `s1-orbits` bucket):
residual std 0.10 km, max 0.29 km at the WV1 / WV2 target latitudes, bias
per satellite below 0.04 km (~0.02 deg of incidence). The WV angle chain is
validated, from the footprint metadata only, against the ESA L2 OCN grid of
**164 products of Sentinel-1A (2015-2026, not used in the calibration), -1C
and -1D** (latitudes -80 to +52 deg, up to 143 imagettes, 2.97 million
cells): **RMSE incidence 0.036 deg, elevation 0.041 deg, heading 0.10 deg**
(S1A alone: 0.021 / 0.033 / 0.10 deg), subswath labels 100 % correct
(`scripts/validate_wv_ocn.py`). The look-angle law latitude term is fitted
on 62588 imagettes of other S1C / S1D days (`scripts/calibrate_wv_look_angle.py`).
The heading uncertainty returned for WV is 0.4 deg (p95 of the worst product,
through the polar turn). Long products need the sliding-window track fit
(`window="auto"`, default). The orbit model is unit- and slot-independent
(checked across the 2026 S1C relocation). Not covered: products with fewer
than 4 imagettes, the commissioning phase of a satellite.

**RCM** (`scripts/validate_rcm_heading.py`, `scripts/calibrate_rcm_beams.py`; truth: the
annotation of 1,689 RCM L1 products of RCM-1/2/3 in 39 beams, between -44 and +57 deg of
latitude, read from `product.xml` only; the
[*RCM geometry: method and evaluation*](https://s1-geometry.readthedocs.io/en/latest/rcm.html)
page walks through the method, the evaluation and the comparison with Sentinel-1):

- **Heading** (|lat| <= 57 deg): the along-track edge of the footprint is within
  **0.066 deg RMSE** (bias +0.003, p95 0.084, max 0.091) of the flight direction at the scene
  centre, no dependence on satellite or beam; the circular-orbit azimuth it replaces is 3.1 deg
  off. The flight direction changes across the swath (median 1.0 deg, up to 4.7 deg near
  57 deg, by meridian convergence); the point heading includes that term and is
  **0.067 deg RMSE** at a range pixel (0.43 deg without it), 0.080 deg over every sampled
  point of the scene.
- **Incidence / elevation**: per-beam cubic profiles of the across-track ground fraction.
  Leave-one-product-out over the 9 beams with 50+ products (197k nodes): **0.078 deg
  incidence, 0.069 deg elevation RMSE**, no satellite offset (RCM-1/2/3: 0.079 / 0.080 /
  0.077 deg). The error grows with latitude (0.046 deg below 15 deg, 0.144 deg at 48-57 deg).
  Interpolating linearly between the edge incidences would be 1.2 deg off with a +1.1 deg bias.
- **Not validated**: nothing above 57 deg (36 % of the catalogue is above 67 deg, mostly
  Arctic ScanSAR; there `heading_validated` is False and `extrapolated` is True), and beams
  with few or no truth products (`n_products`, `calibrated`). Only 37 % of the catalogue sits
  on a beam with 20+ truth products within 10 deg of its latitude range. A residual
  +0.068 / -0.062 deg ascending / descending heading bias is not explained.

**RS2** (`scripts/validate_rs2_heading.py`, `scripts/calibrate_rs2_beams.py`; truth: the
annotation of 540 of the 549 RS2 L1 products available locally, matched to a catalogue segment
through their `imageId` and time overlap; latitudes -51 to +57 deg):

- **Heading**: **0.017 deg RMSE** at the scene centre against the L1 geolocation grid
  (p95 0.039, max 0.089; the circular-orbit azimuth it replaces is 2.8 deg off), 0.085 deg
  over every sampled point of the scene including three along-track positions. 13
  left-looking products: 0.041 deg.
- **Incidence / elevation**: one measured constant per beam plus a satellite-height model
  (rmse 0.12 km). SCWA, leave-one-product-out: **0.074 deg incidence, 0.063 deg elevation**
  (0.06 deg below 15 deg of latitude, 0.12 deg at 45-60 deg). The great-circle cross-track
  position brought it from 0.121 / 0.101 deg.
- **Not validated**: every beam but the four ScanSAR ones (SCWA 534 products, SCWB / SCNA /
  SCNB 2 each, so those three have no leave-one-out figure), which leaves the ~100 other
  positions (XF0W2, DVWF, XF0W3, OSVN, ...) with no incidence / elevation by default, and
  anything beyond -51 / +57 deg. The `catalogue_incidence` fallback was fitted on the same four
  beams (SCWA 0.17 deg RMSE, SCWB 0.33 deg) and is not an independent check.

The
[*RS2 geometry: method and evaluation*](https://s1-geometry.readthedocs.io/en/latest/rs2.html)
page has an explorer on real footprints and shows how little of the catalogue (16.7%) sits on a
beam with a measured constant.

The figures are on different truths and cannot be ranked against the Sentinel-1 ones above
(ESA L2 OCN for S1; the L1 annotation grid for RCM, on the same archive the RCM profiles were
calibrated on): read them as orders of magnitude.

## Roadmap

- [x] IW ground heading `sar_ground_heading = F(ref_lat, SAR_polygon)` + U(lat)
- [x] Incidence angle estimator `sar_incidence_angle` (IW + EW, SM spec-based)
- [x] Elevation angle estimator `sar_elevation_angle` (IW + EW, SM spec-based)
- [x] WV incidence / elevation / heading from the OData metadata only
- [x] WV validation on S1A / S1C / S1D (164 products, -80 to +52 deg)
- [x] WV look-angle law recalibrated (northern-hemisphere bias removed)
- [x] WV heading uncertainty (0.4 deg)
- [x] RCM incidence / elevation / heading from the EODMS footprint (39 calibrated beams)
- [ ] RCM validation above 57 deg latitude (needs Arctic L1 products)
- [x] RS2 incidence / elevation / heading from the EODMS footprint (ScanSAR beams calibrated)
- [ ] RS2 beams other than SCWA / SCWB / SCNA / SCNB, and latitudes beyond -51 / +57 deg
      (needs more RS2 L1 products)

## Development

```bash
python -m pip install -e '.[parquet,test]' pre-commit
pre-commit run --all-files   # ruff + file hygiene
python -m pytest -q          # test suite
```

GitHub workflows: `CI` (pre-commit, pytest + coverage on Python 3.11-3.13,
examples), `Build` (wheel + CLI smoke test), `Docs` (sphinx -W), `Publish`
(PyPI on release; the version is the git tag, via `hatch-vcs`). See
[CONTRIBUTING.md](CONTRIBUTING.md) and [CHANGELOG.md](CHANGELOG.md). Container image:
`apptainer build s1-geometry.sif apptainer.def`.
