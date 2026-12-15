RS2 geometry: method and evaluation
===================================

An interactive, single-page walk through the RADARSAT-2 (RS2) work: the method, how it was
calibrated and evaluated, which part of the catalogue it covers, and real examples.

.. raw:: html

   <iframe id="rs2-frame" src="rs2_dashboard.html" loading="lazy"
           title="RS2 geometry: method and evaluation (interactive)"
           style="width:100%;height:80vh;min-height:520px;border:1px solid var(--color-background-border);border-radius:8px">
     <a href="rs2_dashboard.html">Open the interactive walkthrough</a>
   </iframe>
   <p style="margin:.6em 0 1.4em">
     <a href="rs2_dashboard.html"><strong>Open it on its own page &rarr;</strong></a>
     (full width, easier to read than the frame above)
   </p>
   <script>
   /* the frame follows this page's light / dark switch (same origin; no-op where the browser
      treats the two files as different origins, e.g. a built copy opened from disk) */
   (function () {
     var f = document.getElementById("rs2-frame");
     function sync() {
       try {
         var t = document.body.dataset.theme, r = f.contentDocument.documentElement;
         if (t === "light" || t === "dark") r.dataset.theme = t; else r.removeAttribute("data-theme");
       } catch (e) {}
     }
     f.addEventListener("load", sync);
     new MutationObserver(sync).observe(document.body, {attributes: true, attributeFilter: ["data-theme"]});
     sync();
   })();
   </script>

What is in it
-------------

* `Problem <rs2_dashboard.html#problem>`_: what an EODMS RS2 entry carries, why the catalogue
  ``incidenceAngle`` is only an opt-in fallback, and the left-looking 2.5%.
* `How it works <rs2_dashboard.html#method>`_: the steps from four corners to heading, incidence
  and elevation, and an **explorer** with real footprints (left-looking, descending, Arctic, across
  the dateline, a beam without a constant).
* `Calibration <rs2_dashboard.html#calibration>`_: the L1 truth, the check of its reader, the
  constant of each beam, and the satellite-height model.
* `Evaluation <rs2_dashboard.html#evaluation>`_: heading against the L1 geolocation grid;
  incidence and elevation leave-one-product-out; the flagged catalogue estimate.
* `Coverage <rs2_dashboard.html#coverage>`_: which beams and latitudes of the catalogue have a
  measured constant, and which do not.
* `Samples <rs2_dashboard.html#samples>`_: one catalogue day through the table helper.
* `Limits <rs2_dashboard.html#limits>`_: what is not validated, and what would extend it.

Read the accuracy figures with the coverage in mind: nearly all the truth is one beam (SCWA), and
only a sixth of the catalogue is on a beam with a measured constant.

Where the rest is
-----------------

* :doc:`usage`: calling it (``estimate_geometry(..., mode="RS2")``, the table helper and the
  ``s1-geometry rs2`` command).
* :doc:`methodology`: the method in plain English.
* :doc:`certification`: the numbers.
* :doc:`api/s1_geometry.rs2`: the API.

Rebuilding the page
-------------------

Read the Docs does not have the RS2 tables the page is computed from, so the page is rendered
locally and the result, ``docs/_extra/rs2_dashboard.html``, is committed.  Rerun the generator,
and commit the file, whenever the RS2 code, the beam constants or the validation tables change:

.. code-block:: bash

   pixi run python scripts/make_rs2_dashboard.py          # writes docs/_extra/rs2_dashboard.html

Every RS2 figure in it is computed from the shipped code and those tables, not typed in.  The one
exception is the cross-track error of the flat frame the model replaced, measured during
development and labelled as such on the page.
