"""Sphinx configuration for the s1_geometry documentation."""

import sys
from pathlib import Path

# the package lives under src/, so autodoc needs it on the path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

project = "s1-geometry"
copyright = "2026, LOPS Laboratory for Ocean Physics and Satellite remote sensing"
author = "umr-lops"
try:
    from importlib.metadata import version as _version

    release = _version("s1-geometry")
except Exception:  # docs built from a source tree without install
    release = "unknown"

extensions = [
    "sphinx.ext.autodoc",
    "sphinx.ext.napoleon",
    "sphinx.ext.autosummary",
    "sphinx.ext.viewcode",
    "myst_parser",
]
autosummary_generate = True

exclude_patterns = ["_build", "Thumbs.db", ".DS_Store"]

# pre-rendered pages copied as-is to the root of the site (rcm_dashboard.html: built by
# scripts/make_rcm_dashboard.py from tables that are not in the repository, so it is committed)
html_extra_path = ["_extra"]

html_theme = "furo"
html_title = "s1-geometry"
