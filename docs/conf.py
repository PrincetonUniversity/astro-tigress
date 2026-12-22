# Sphinx configuration for the TIGRESS public data release book.
#
# This replaces the former jupyter-book 1.x `_config.yml`. Jupyter Book 1 was a
# thin wrapper around Sphinx but pins Sphinx < 8, which in turn caps docutils
# below 0.22. Building directly with Sphinx lets us use docutils >= 0.23.1
# while keeping the same theme, MyST notebooks, `_toc.yml`, and bibliography.
#
# Build with (from the repository root):
#     PYTHONPATH=./ sphinx-build -b html docs docs/_build/html

project = "TIGRESS public data release"
author = "Chang-Goo Kim"
copyright = "2023"

extensions = [
    "myst_nb",
    "sphinx_external_toc",
    "sphinx_book_theme",
    "sphinx_copybutton",
    "sphinx_togglebutton",
    "sphinx.ext.autodoc",
    "sphinx.ext.napoleon",
    "sphinx.ext.viewcode",
    "sphinx.ext.autosummary",
    "sphinxcontrib.bibtex",
]

exclude_patterns = ["**.ipynb_checkpoints", ".DS_Store", "Thumbs.db", "_build"]

# --- Table of contents (_toc.yml, jb-book format) ---------------------------
external_toc_path = "_toc.yml"
external_toc_exclude_missing = True

# --- MyST / notebooks ---------------------------------------------------------
myst_enable_extensions = ["colon_fence", "dollarmath", "linkify", "substitution"]
myst_url_schemes = ["mailto", "http", "https"]
nb_execution_mode = "off"
nb_execution_timeout = 100
nb_output_stderr = "show"
suppress_warnings = ["myst.domains"]
numfig = True

# --- API docs -----------------------------------------------------------------
autosummary_generate = True

# --- Bibliography -------------------------------------------------------------
bibtex_bibfiles = ["references.bib"]
bibtex_reference_style = "author_year"

# --- HTML output --------------------------------------------------------------
html_theme = "sphinx_book_theme"
html_title = project
html_logo = "tigress_logo.jpg"
html_sourcelink_suffix = ""
html_static_path = ["_static"]
html_css_files = ["custom.css"]
pygments_style = "sphinx"
html_theme_options = {
    "repository_url": "https://github.com/PrincetonUniversity/astro-tigress",
    "repository_branch": "master",
    "path_to_docs": "docs",
    "use_repository_button": True,
    "use_issues_button": True,
    "home_page_in_toc": True,
    "search_bar_text": "Search this book...",
    # pydata-sphinx-theme >= 0.20 otherwise adds a top navbar with a second
    # search field; sphinx-book-theme already has search in the sidebar.
    "navbar_persistent": [],
}
# sphinx-external-toc writes index.html as a redirect to the root page (intro).
