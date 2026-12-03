# Configuration file for the Sphinx documentation builder.
#
# This file only contains a selection of the most common options. For a full
# list see the documentation:
# https://www.sphinx-doc.org/en/master/usage/configuration.html

# -- Path setup --------------------------------------------------------------

# If extensions (or modules to document with autodoc) are in another directory,
# add these directories to sys.path here. If the directory is relative to the
# documentation root, use os.path.abspath to make it absolute, like shown here.
#
import os
import subprocess
import sys
from pathlib import Path
sys.path.insert(0, os.path.abspath('.'))
from datetime import date
from xml.etree import ElementTree

from sphinx.ext.linkcode import add_linkcode_domain

# -- Project information -----------------------------------------------------
project = 'CADET-Core'
copyright = f'2008-{date.today().year}'
author = 'CADET-Core Authors'

# -- General configuration ---------------------------------------------------

# Add any Sphinx extension module names here, as strings. They can be
# extensions coming with Sphinx (named 'sphinx.ext.*') or your custom
# ones.
extensions = [
    'sphinx.ext.todo',
    'sphinx.ext.githubpages',
    'sphinx_sitemap',
    'sphinxcontrib.bibtex',
    'sphinx_multiversion',
    "myst_parser",
    "breathe",
    "sphinx.ext.linkcode",
]

# C++ reference from Doxygen XML (doc/cadet.doxyfile, GENERATE_XML)
breathe_default_project = "cadet"
breathe_domain_by_extension = {"h": "c"}  # cadet.h is the C-API


def build_doxygen_xml(app):
    """Run Doxygen for the version being built, if that version has API pages.

    sphinx-multiversion builds every version with this conf.py, so the
    Doxyfile and the output path are taken from the version's own source
    directory rather than from the directory of this file.
    """
    srcdir = Path(app.srcdir)
    if not (srcdir / "api").is_dir():
        return
    result = subprocess.run(
        ["doxygen", "cadet.doxyfile"],
        cwd=srcdir,
        capture_output=True,
        text=True,
    )
    if result.returncode != 0:
        raise RuntimeError(f"Doxygen failed in {srcdir}:\n{result.stderr}")
    xmldir = srcdir / "doxy" / "xml"
    app.config.breathe_projects = {"cadet": str(xmldir)}
    read_source_locations(xmldir)
    source_ref[0] = app.config.smv_current_version or "master"


# Source links: linkcode passes the declaration's ids, which are looked up
# in the file and line locations that Doxygen records for qualified names.
add_linkcode_domain("cpp", ["ids"], override=True)
add_linkcode_domain("c", ["ids"], override=True)
source_locations = {}
source_ref = ["master"]


def read_source_locations(xmldir):
    """Map each qualified name to the first file and line Doxygen records for it."""
    for xmlfile in sorted(xmldir.glob("*.xml")):
        root = ElementTree.parse(xmlfile).getroot()
        for compound in root.iter("compounddef"):
            entries = [(compound.findtext("compoundname"), compound.find("location"))]
            entries += [
                (member.findtext("qualifiedname") or member.findtext("name"), member.find("location"))
                for member in compound.iter("memberdef")
            ]
            for name, location in entries:
                if name and location is not None and "line" in location.attrib:
                    source_locations.setdefault(name, (location.get("file"), location.get("line")))


def linkcode_resolve(domain, info):
    ids = info.get("ids")
    if not ids:
        return None
    if domain == "c":
        name = ids[0].removeprefix("c.").replace(".", "::")
    else:
        # The last id reads "qualified::name__parameters", with a trailing C
        # for const member functions without parameters.
        name = ids[-1].split("__")[0]
        if name not in source_locations and name.endswith("C"):
            name = name[:-1]
    if name not in source_locations:
        return None
    file, line = source_locations[name]
    return f"https://github.com/cadet/CADET-Core/blob/{source_ref[0]}/{file}#L{line}"


def setup(app):
    app.connect("builder-inited", build_doxygen_xml)


# Bibliography
bibtex_bibfiles = ['literature.bib']
# Myst
myst_enable_extensions = [
    "amsmath",
    "colon_fence",
    "deflist",
    "dollarmath",
]
source_suffix = {
    ".rst": "restructuredtext",
    ".txt": "markdown",
    ".md": "markdown",
}

# Multiversion

smv_tag_whitelist = r"^v\d+\.\d+\.\d+((a|b|rc)\d+)?$"  # PEP 440 releases and pre-releases
smv_released_pattern = (
    r"^(heads|remotes/origin)/\d+\.\d+\.X$"
    r"|^tags/v\d+\.\d+\.\d+((a|b|rc)\d+)?$"
)  # semver/PEP440 releases and PEP 440 pre-releases
smv_branch_whitelist = r"^(master|v5\.1\.X)$"
smv_remote_whitelist = r"^origin$"          # Use branches from remote origin
smv_outputdir_format = '{ref.name}'         # Use the branch/tag name

# Add any paths that contain templates here, relative to this directory.
templates_path = ['_templates']

# List of patterns, relative to source directory, that match files and
# directories to ignore when looking for source files.
# This pattern also affects html_static_path and html_extra_path.
exclude_patterns = []

# Support for labelling and referencing equations
numfig = True
math_numfig = True
numfig_secnum_depth = 2
math_eqref_format = '{number}'

# -- Options for HTML output -------------------------------------------------

# The theme to use for HTML and HTML Help pages.  See the documentation for
# a list of builtin themes.
#
html_theme = 'sphinx_book_theme'
html_logo = '_static/cadet_logo.png'
html_theme_options = {
    'show_toc_level': 2,
    'use_download_button': True,
    'repository_url': 'https://github.com/cadet/CADET-Core',
    'use_repository_button': True,
    'use_issues_button': True,
    'navbar_persistent': [],
}

html_favicon = '_static/cadet_icon.png'
html_title = 'CADET'
html_baseurl = 'https://cadet.github.io/core/master/'
sitemap_url_scheme = '{link}'
html_static_path = ['_static']
html_sidebars = {
    '**': [
        'navbar-logo.html',
        'search-field.html',
        'sbt-sidebar-nav.html',
        'versioning.html',
    ]
}

html_output_encoding = 'utf-8'
