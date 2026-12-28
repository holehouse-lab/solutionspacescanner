"""
SolutionSpaceScanner
Python package to perform solution state scanning and generate ABSINTH parameter files
"""

import os

from .solutionspacescanner import __version__, release_date

__all__ = ["__version__", "release_date", "get_data"]

# directory this file lives in; the shipped data files sit in data/ beneath it
_ROOT = os.path.abspath(os.path.dirname(__file__))


def get_data(path: str) -> str:
    """
    Return the absolute path to a data file shipped with the package.

    Parameters
    ----------
    path : str
        Path of the file (or directory) relative to the package's ``data/``
        directory, e.g. ``'abs3.2_opls.prm'`` or ``'test_data/good_mtfe.mtfe'``.

    Returns
    -------
    str
        Absolute path to the requested file. Note that this function doesn't
        check the file exists - it just builds the path.

    """
    return os.path.join(_ROOT, "data", path)
