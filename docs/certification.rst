Validation against ESA L2 OCN
=============================

The library is checked against the ESA Sentinel-1 Level-2 OCN products,
which carry, on their ``owi`` grid, the incidence angle
(``owiIncidenceAngle``), the radar elevation angle (``owiElevationAngle``)
and the ground heading (``owiHeading``) computed by ESA from the full orbit
and attitude data.  s1-geometry is run on the same grid cells **from the
catalogue footprint only** and the difference (model − ESA) is analysed.
How the models work is explained in :doc:`methodology`.

All the figures and tables of this page are produced by
``scripts/make_figures.py`` (examples, IW / EW sample) and
``scripts/validate_wv_ocn.py`` (WV); the per-example statistics are in
``_static/certification/stats.json``.

.. include:: _generated/example_products.inc


Examples
--------

One ascending and one descending product per mode.  For IW and EW, each row
shows the ESA field, the error map and the error distribution; for WV, the
mean of each imagette (ESA: circles, model: lines) and the error
distribution over all the cells.

IW
^^

Ascending: |iw_asc_product|

.. image:: _static/figures/example_iw_asc.png
   :class: only-light
   :width: 100%
   :align: center
   :alt: IW ascending example: ESA fields, error maps and error distributions

.. image:: _static/figures/example_iw_asc_dark.png
   :class: only-dark
   :width: 100%
   :align: center
   :alt: IW ascending example: ESA fields, error maps and error distributions

Descending: |iw_desc_product|

.. image:: _static/figures/example_iw_desc.png
   :class: only-light
   :width: 100%
   :align: center
   :alt: IW descending example: ESA fields, error maps and error distributions

.. image:: _static/figures/example_iw_desc_dark.png
   :class: only-dark
   :width: 100%
   :align: center
   :alt: IW descending example: ESA fields, error maps and error distributions

EW
^^

Ascending: |ew_asc_product|

.. image:: _static/figures/example_ew_asc.png
   :class: only-light
   :width: 100%
   :align: center
   :alt: EW ascending example: ESA fields, error maps and error distributions

.. image:: _static/figures/example_ew_asc_dark.png
   :class: only-dark
   :width: 100%
   :align: center
   :alt: EW ascending example: ESA fields, error maps and error distributions

Descending: |ew_desc_product|

.. image:: _static/figures/example_ew_desc.png
   :class: only-light
   :width: 100%
   :align: center
   :alt: EW descending example: ESA fields, error maps and error distributions

.. image:: _static/figures/example_ew_desc_dark.png
   :class: only-dark
   :width: 100%
   :align: center
   :alt: EW descending example: ESA fields, error maps and error distributions

The IW / EW error grows towards the edges of the swath and of each
sub-swath: the off-nadir angle is interpolated as a straight line from the
near to the far range line, whereas IW and EW are made of 3 and 5 sub-swaths,
each with its own beam.  EW, twice as wide, carries the larger error.

WV
^^

Ascending: |wv_asc_product|

.. image:: _static/figures/example_wv_asc.png
   :class: only-light
   :width: 100%
   :align: center
   :alt: WV ascending example: imagette means and error distributions

.. image:: _static/figures/example_wv_asc_dark.png
   :class: only-dark
   :width: 100%
   :align: center
   :alt: WV ascending example: imagette means and error distributions

Descending: |wv_desc_product|

.. image:: _static/figures/example_wv_desc.png
   :class: only-light
   :width: 100%
   :align: center
   :alt: WV descending example: imagette means and error distributions

.. image:: _static/figures/example_wv_desc_dark.png
   :class: only-dark
   :width: 100%
   :align: center
   :alt: WV descending example: imagette means and error distributions

Statistics of the examples
^^^^^^^^^^^^^^^^^^^^^^^^^^

.. include:: _generated/example_stats.inc


WV: Sentinel-1A, -1C and -1D
----------------------------

``scripts/validate_wv_ocn.py`` runs the metadata-only chain -- the product
footprint (the ``manifest.safe`` imagette rings, identical to the CDSE OData
``Footprint``), ``r_s`` from the orbit model of :mod:`s1_geometry.orbit`,
``window="auto"`` -- on every ``owi`` cell of every imagette (the ``osw``
imagette centre for the products before mid-2020, whose WV ``owi`` grid is
empty).  Sample: one day per month (three products per day spread over the
day) for S1C (2025-2026) and S1D (2026), S1A 2025-2026 plus one day per year
2015-2024; 164 products, latitudes -80 to +52°, up to 143 imagettes,
2,974,963 cells.  Per product statistics:
``_static/certification/wv_validation_s1acd.csv``.

Look-angle law recalibration.  The first law (a linear latitude term fitted
on 64 mostly southern-hemisphere products) had an incidence bias growing in
the northern hemisphere (+0.6° at 30 N, +0.9° at 45-50 N).  The latitude
term is now a°ree-5 polynomial, fitted by
``scripts/calibrate_wv_look_angle.py`` (one Newton step per imagette on the
incidence error) on 62,588 imagettes of 1,205 S1C / S1D products of *other*
days than the validation sample (latitudes -79.5 to +86°); S1A is not used
in the fit.

.. list-table::
   :header-rows: 1

   * - satellite
     - products
     - incidence RMSE
     - elevation RMSE
     - heading RMSE
     - incidence max error
   * - S1A
     - 75
     - 0.021°
     - 0.033°
     - 0.097°
     - 0.159°
   * - S1C
     - 57
     - 0.019°
     - 0.032°
     - 0.096°
     - 0.163°
   * - S1D
     - 32
     - 0.069°
     - 0.065°
     - 0.123°
     - 0.475°
   * - all
     - 164
     - 0.036°
     - 0.041°
     - 0.103°
     - 0.475°
   * - first law
     - 163
     - 0.233°
     - 0.224°
     - 0.098°
     - 1.634°

Subswath (WV1 / WV2) labels are 100 % correct and no cell falls outside the
footprint.  The incidence bias is below 0.08° in every latitude band.  The
heading p95 error of the worst product is 0.36° (S1D products through the
polar turn), hence the WV heading uncertainty of 0.4°.  Long products need
the sliding-window track fit (``window="auto"``): with a single track geometry
their heading RMSE is 0.36 instead of 0.09°.

Excluded from the statistics:

* the S1C commissioning phase (before 2025-03-08, no S1C POEORB, orbit not
  yet the reference one);
* end-of-datatake products with 2 imagettes (at least 4 are needed);
* reference headings known to be wrong: ``owiHeading`` of the IPF 003.31
  products (2021: 357° on a descending pass), imagettes whose
  ``owiHeading`` is constant at 90.0004° (an ESA default value, seen near
  the antimeridian), and ``oswHeading`` (before mid-2020; a different
  quantity, 1-6° away from the ground-track heading).

The centre of an imagette ring is the mean of its *closed* ring vertices (the
first vertex counted twice), the convention of the CDSE footprints the
look-angle law is calibrated with.

.. image:: _static/figures/validation_wv_latitude.png
   :class: only-light
   :width: 100%
   :align: center
   :alt: WV incidence bias and heading RMSE per product against latitude

.. image:: _static/figures/validation_wv_latitude_dark.png
   :class: only-dark
   :width: 100%
   :align: center
   :alt: WV incidence bias and heading RMSE per product against latitude


IW and EW: sample of 2026 products
----------------------------------

Two Sentinel-1D products every fourth day of 2026 for IW and for EW (every
fourth grid cell).  Products whose footprint-derived pass direction differs
from the catalogue ``orbitDirection``, or whose ESA grid is not covered by
the model (partial-swath footprints), are left out; the per-product values
are in ``_static/certification/iw_ew_validation_2026.csv``.

Kept: 41 of 46 IW and 19 of 29 EW products.  Median per-product RMSE below
60° of latitude: IW incidence 0.54°, heading 0.50°; EW incidence 1.44°,
heading 0.50°.  Beyond 60°: IW 2.5° / 2.5°, EW 2.1° / 5.5° (heading
polynomials extrapolated, polar turn).  Left out: 5 IW products (72-77° S)
and 8 EW products (mostly beyond 60° N) whose footprint-derived pass
direction is wrong, and 2 EW products only partly covered.

.. image:: _static/figures/validation_iw_ew_latitude.png
   :class: only-light
   :width: 100%
   :align: center
   :alt: IW and EW incidence bias and heading RMSE per product against latitude

.. image:: _static/figures/validation_iw_ew_latitude_dark.png
   :class: only-dark
   :width: 100%
   :align: center
   :alt: IW and EW incidence bias and heading RMSE per product against latitude


Orbit model stability
---------------------



The figure is on the :doc:`methodology` page.


RCM (RADARSAT Constellation Mission)
------------------------------------

Truth is the annotation of 1,689 RCM L1 products (RCM-1, -2 and -3, 39 beams, 2020-2026,
between -44 and +57 degrees of latitude): the incidence table, the geolocation grid and the
satellite state vectors of ``metadata/product.xml``, never the imagery
(``scripts/build_rcm_l1_truth.py``).  Two xsar netCDF products are the independent check of
that reader (incidence 0.0000 degrees, elevation 0.008-0.021 degrees).

.. list-table:: Footprint heading against the L1 geolocation grid (``scripts/validate_rcm_heading.py``)
   :header-rows: 1

   * - Quantity
     - RMSE (deg)
   * - Footprint heading, flight direction at the scene centre (bias +0.003, p95 0.084, max 0.091)
     - 0.066
   * - Circular-orbit azimuth, the yardstick of ``heading_offset_deg``
     - 3.08
   * - One range pixel, product heading
     - 0.43
   * - One range pixel, ``RCMFootprint.heading_at`` (meridian convergence)
     - 0.067
   * - Every sampled point, three along-track positions
     - 0.080 (max 0.33)

The fitted convergence slope is 0.983 (residual 0.002 degrees).  The heading changes across
the swath by a median 1.0 degrees (up to 4.7 degrees near 57 degrees).  A mirror-image bias by
pass (+0.068 degrees ascending, -0.062 degrees descending) is unexplained.  It does not depend
on satellite or beam.

Incidence and elevation are per-beam cubic profiles of the across-track ground fraction.
Leave-one-product-out over the 9 beams with 50 or more products (197k nodes): **0.078 degrees
incidence and 0.069 degrees elevation RMSE** (per-product p95 0.04-0.16 degrees), RCM-1/2/3
0.079 / 0.080 / 0.077 degrees with a bias within 0.002 degrees.  The error grows with
latitude:

.. list-table::
   :header-rows: 1

   * - Latitude
     - < 15
     - 15-30
     - 30-40
     - 40-48
     - 48-57
   * - Incidence RMSE (deg)
     - 0.046
     - 0.079
     - 0.109
     - 0.117
     - 0.144

Linear interpolation between the edge incidences, as done for S1, would be 1.2 degrees off
with a +1.1 degrees bias on the wide ScanSAR beams.

Limits:

* Nothing is validated above 57 degrees of latitude, where 36 % of the catalogue lies
  (mostly Arctic ScanSAR).  There ``heading_validated`` is False and ``extrapolated`` is True.
* Beams with few truth products are not validated (``n_products``); a single-product beam
  shows RMSE 0 only because 123 nodes fit 4 parameters.  A beam without a profile returns
  no incidence / elevation (``calibrated`` is False).  Only 37 % of the catalogue lies on a
  beam with 20 or more truth products within 10 degrees of its latitude range.
* The Sentinel-1 figures above (ESA L2 OCN) and these (L1 annotation, the archive the
  profiles were fitted on) are different truths: compare orders of magnitude, not ranks.

RS2 (RADARSAT-2)
----------------

Truth is the annotation of the 549 RS2 L1 products on the local archive (547 readable, 540
matched to a catalogue segment through ``imageId`` and the overlap of the zero-Doppler line
times): the tie-point grid, the state vectors and the annotated near / far incidence of
``product.xml`` (``scripts/build_rs2_l1_truth.py``).  Checks on the reader itself: geometric
incidence at the product edges against the annotated near / far incidence 0.001 degrees mean
(max 0.016), satellite height against the annotation +0.006 km (sd 0.064).  The products are
541 SCWA, and two each of SCWB, SCNA and SCNB, between -51 and +57 degrees of latitude; 13 are
left-looking.

.. list-table:: Footprint heading against the L1 geolocation grid (``scripts/validate_rs2_heading.py``)
   :header-rows: 1

   * - Quantity
     - RMSE (deg)
   * - Footprint heading at the scene centre (bias -0.001, p95 0.039, max 0.089)
     - 0.017
   * - Circular-orbit azimuth
     - 2.79
   * - ``heading_at`` at the range pixels of the middle chord
     - 0.028
   * - Every sampled point, three along-track positions (p95 0.119, max 0.313)
     - 0.085
   * - The 13 left-looking products, scene centre
     - 0.041

Incidence and elevation, SCWA (534 products), leave-one-product-out: **0.074 degrees incidence
and 0.063 degrees elevation RMSE**, the same as in-sample (0.074 / 0.063) and as a run with the
true satellite height (0.074 / 0.063), so the one-constant model is not overfitted.  By absolute
latitude: 0.059 degrees (<15), 0.070 (15-30), 0.096 (30-45), 0.120 (45-60); ascending 0.0735 and
descending 0.0740.  A flat cross-track coordinate gave 0.121 / 0.101 degrees.

Through the public API on 5,937 mid-line points: SCNA 0.031, SCNB 0.007, SCWA 0.054, SCWB 0.045
degrees incidence RMSE (calibrated); with the catalogue fallback SCNA 0.057, SCNB 0.041,
SCWA 0.173 (bias +0.156) and SCWB 0.332 (bias -0.322).

Limits:

* Only the four ScanSAR beams have a constant; SCWA is 534 of the 540 products, so SCWB, SCNA and
  SCNB rest on two products each and have no leave-one-out figure.  The roughly 100 other
  beams (the largest uncovered: XF0W2, DVWF, XF0W3, OSVN, S5) return no incidence / elevation
  by default and are **not validated** in any mode.
* The catalogue fallback is not independent: its 0.55 degrees offset was derived from the same
  four beams.
* Nothing is validated beyond -51 and +57 degrees of latitude; only 3 products lie at 50-60
  degrees.
* The height harmonic was fitted on all products; the leave-one-product-out excludes only the
  beam constant.

SM (stripmap)
-------------

No SM Level-2 product exists in the CDSE archive (2014-2026), so the SM
chain is **specification-based and not validated** against ESA data (see
:doc:`methodology`).
