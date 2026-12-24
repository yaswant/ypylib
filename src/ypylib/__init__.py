"""
A general purpose Python library for satellite/model data display.
"""

from importlib.metadata import PackageNotFoundError, version

# from . import mdbx, mplconfigx, geo, rpole_util, aeronetx, sdf, stats, utils
# from .utils import log

try:
    __version__ = version("ypylib")
except PackageNotFoundError:  # pragma: no cover
    __version__ = "0+unknown"
__author__ = "Yaswant Pradhan"
__email__ = "@metoffice.gov.uk"
__maintainer__ = "Yaswant Pradhan"
__status__ = "Production"
__copyright__ = "(C) Yaswant Pradhan. All rights reserved."
