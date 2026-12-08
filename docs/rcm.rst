RCM geometry: method and evaluation
===================================

An interactive, single-page walk through everything done for the RADARSAT Constellation Mission
(RCM): the method, how it works, how it was calibrated and evaluated, real examples, and how the
result compares with Sentinel-1.

.. raw:: html

   <iframe id="rcm-frame" src="rcm_dashboard.html" loading="lazy"
           title="RCM geometry: method and evaluation (interactive)"
           style="width:100%;height:80vh;min-height:520px;border:1px solid var(--color-background-border);border-radius:8px">
     <a href="rcm_dashboard.html">Open the interactive walkthrough</a>
   </iframe>
   <p style="margin:.6em 0 1.4em">
     <a href="rcm_dashboard.html"><strong>Open it on its own page &rarr;</strong></a>
     (full width, easier to read than the frame above)
   </p>
   <script>
   /* the frame follows this page's light / dark switch (same origin; no-op where the browser
      treats the two files as different origins, e.g. a built copy opened from disk) */
   (function () {
     var f = document.getElementById("rcm-frame");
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

The walkthrough scrolls inside its frame; the page on its own has the full width.  It has a light
and a dark theme, and the charts have tooltips (the main ones a table view).

What is in it
-------------

* `Problem <rcm_dashboard.html#problem>`_: why the catalogue ``incidenceAngle`` cannot be used
  (one value per beam *mode*), and what the EODMS footprint does give.
* `How it works <rcm_dashboard.html#method>`_: the steps from a 4-vertex footprint to heading,
  incidence and elevation, and an **explorer**: pick a real footprint and drag across the swath to
  see the three angles change.
* `Calibration <rcm_dashboard.html#calibration>`_: the 39 per-beam profiles, how many products
  stand behind each, and the leave-one-product-out error of each beam.
* `Evaluation <rcm_dashboard.html#evaluation>`_: heading, incidence and elevation against the L1
  annotation, by latitude, position in the swath and satellite; how much of the catalogue is
  covered.
* `Samples <rcm_dashboard.html#samples>`_: one full day of the catalogue and a table of products
  from the busiest beams, with the code that produced them.
* `Comparison with Sentinel-1 <rcm_dashboard.html#s1>`_: the RCM figures next to the IW, EW and
  WV ones, and how the two methods differ.
* `Limits <rcm_dashboard.html#limits>`_: what is not validated (above 57° of latitude), and what
  would extend it.

Read the comparison as a scale, not a ranking: the Sentinel-1 truth is the ESA L2 OCN product and
the RCM truth is the L1 annotation, and the RCM profiles are scored leave-one-product-out on the
archive they were fitted on.

Where the rest is
-----------------

* :doc:`usage`: calling it (``estimate_geometry(..., mode="RCM")``, the table helper and the
  ``s1-geometry rcm`` command).
* :doc:`methodology`: the method in plain English.
* :doc:`certification`: the numbers, with the Sentinel-1 ones.
* :doc:`api/s1_geometry.rcm`: the API.

Rebuilding the page
-------------------

Read the Docs does not have the RCM tables the page is computed from (the L1 truth, the
leave-one-product-out residuals, the heading validation, the catalogue audit), so the page is
rendered locally and the result, ``docs/_extra/rcm_dashboard.html``, is committed.  Sphinx copies
it to the root of the site (``html_extra_path`` in ``docs/conf.py``).  Rerun the generator, and
commit the file, whenever the RCM code, the profiles or the validation tables change:

.. code-block:: bash

   pixi run python scripts/make_rcm_dashboard.py          # writes docs/_extra/rcm_dashboard.html

Every RCM figure in it is computed from the shipped code and those tables, not typed in; only the
Sentinel-1 reference figures are constants, copied from :doc:`certification`.
