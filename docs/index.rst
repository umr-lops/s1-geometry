s1-geometry
===========

Incidence angle, radar elevation angle and ground heading of a Sentinel-1
SAR acquisition, computed **from the catalogue metadata only**: the
footprint polygon of the CDSE catalogue (OData ``Footprint`` /
``GeoFootprint``) and a reference point.  No SAR data, no orbit file.

* **IW / EW / SM**: incidence and elevation at a reference point from the
  4-corner footprint, and the IW ground heading model with a
  latitude-dependent uncertainty (SM is specification-based, not validated);
* **WV (Wave mode)**: incidence, elevation and heading at any point of the
  product, from the imagette footprints and a metadata-only orbit model --
  0.04° incidence RMSE against 164 ESA L2 OCN products of S1A, S1C and S1D;
* **RCM (RADARSAT Constellation Mission)**: incidence, elevation and heading from the EODMS
  catalogue footprint, the pass direction and the beam -- 0.07° heading and 0.08° incidence
  RMSE against 1,689 RCM L1 products, up to 57° of latitude (``mode="RCM"``); the
  :doc:`RCM geometry: method and evaluation <rcm>` walks through the method, the evaluation and
  the comparison with Sentinel-1;
* **RS2 (RADARSAT-2)**: the same from the EODMS catalogue footprint, the pass direction, the
  antenna side and the beam -- 0.02° heading RMSE and 0.07° incidence RMSE against 540 RS2 L1
  products, for the ScanSAR beams only (``mode="RS2"``); the
  :doc:`RS2 geometry: method and evaluation <rs2>` page shows the method, the evaluation and
  what part of the catalogue is covered.

::

   from s1_geometry import estimate_geometry

   iw = estimate_geometry(footprint, ref_lon=10.5, ref_lat=36.59, mode="IW")
   wv = estimate_geometry(odata_footprint, ref_lon=-76.7, ref_lat=-29.3, mode="WV")
   print(wv.incidence_deg, wv.elevation_deg, wv.heading_deg)

.. code-block:: bash

   pip install s1-geometry
   s1-geometry angles footprint.geojson --lon 10.5 --lat 36.59 --mode IW
   s1-geometry wv "<OData Footprint WKT>" --lon -76.7 --lat -29.3
   s1-geometry rcm footprint.geojson --orbit Ascending --beam SC50MA
   s1-geometry rs2 footprint.geojson --orbit Descending --beam SCWA

.. image:: _static/figures/method_geometry.png
   :class: only-light
   :width: 100%
   :alt: Viewing geometry: satellite, nadir, imaged point and the angles

.. image:: _static/figures/method_geometry_dark.png
   :class: only-dark
   :width: 100%
   :alt: Viewing geometry: satellite, nadir, imaged point and the angles

Start with :doc:`methodology` (what goes in, how it works, how it was
calibrated), then :doc:`usage`; :doc:`certification` gives the comparison
with the ESA products.  Cite the software with its Zenodo DOI (see the
README).

.. toctree::
   :maxdepth: 2

   methodology
   usage
   certification
   rcm
   rs2
   api/s1_geometry
