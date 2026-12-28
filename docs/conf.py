# Configuration file for the Sphinx documentation builder.
#
# For the full list of options see https://www.sphinx-doc.org/en/master/usage/configuration.html

import os
import sys

# make the package importable straight from the source tree, so the docs build
# whether or not solutionspacescanner has been installed
sys.path.insert(0, os.path.abspath(os.path.join("..", "src")))

import solutionspacescanner  # noqa: E402

# -- Project information -----------------------------------------------------

project = "SolutionSpaceScanner"
copyright = "2017-2026, Alex Holehouse & Shahar Sukenik"
author = "Alex Holehouse & Shahar Sukenik"

# the full version (e.g. 0.1.4), dropping any local '+<distance>.g<commit>' part
release = solutionspacescanner.__version__.split("+")[0]

# the short X.Y version
version = ".".join(release.split(".")[:2])


# -- General configuration ---------------------------------------------------

extensions = [
    "sphinx.ext.autodoc",
    "sphinx.ext.mathjax",
    "sphinx.ext.napoleon",
    # lets the changelog page pull in ../changelog.md
    "myst_parser",
]

# numpy-style docstrings only
napoleon_google_docstring = False
napoleon_numpy_docstring = True

# keep functions in the order they appear in the source
autodoc_member_order = "bysource"

templates_path = ["_templates"]
source_suffix = {".rst": "restructuredtext", ".md": "markdown"}
master_doc = "index"
language = "en"
exclude_patterns = ["_build", "Thumbs.db", ".DS_Store", "README.md", "_static/README.md", "_templates/README.md"]
pygments_style = "sphinx"


# -- Options for HTML output -------------------------------------------------

html_theme = "sphinx_rtd_theme"
html_static_path = ["_static"]
htmlhelp_basename = "solutionspacescannerdoc"
