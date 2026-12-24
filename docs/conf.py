project = "ypylib"
author = "Yaswant Pradhan"
extensions = [
    "myst_parser",
    "sphinx.ext.autodoc",
    "sphinx.ext.napoleon",
    "sphinx.ext.viewcode",
    "sphinx.ext.doctest",
]
html_theme = "furo"
exclude_patterns = ["_build"]
# Optional / site-specific dependencies are mocked so API docs build anywhere.
autodoc_mock_imports = ["cartopy", "iris", "metdb", "pyhdf", "mpl_toolkits.basemap"]
autodoc_member_order = "bysource"
