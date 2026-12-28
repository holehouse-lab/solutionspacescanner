"""
Tests for version resolution in ``src/solutionspacescanner/solutionspacescanner.py``.
"""

import os
import sys
import types
from importlib import metadata

import pytest

import solutionspacescanner
from solutionspacescanner import solutionspacescanner as package_metadata


def _raise_not_found(name: str) -> str:
    raise metadata.PackageNotFoundError(name)


def test_version_is_a_non_empty_string() -> None:
    assert isinstance(solutionspacescanner.__version__, str)
    assert len(solutionspacescanner.__version__) > 0
    assert solutionspacescanner.__version__ == package_metadata.__version__


def test_release_date_is_exported() -> None:
    assert solutionspacescanner.release_date == package_metadata.release_date


def test_falls_back_to_package_metadata(monkeypatch: pytest.MonkeyPatch) -> None:
    # a None entry in sys.modules makes `from ._version import ...` raise
    monkeypatch.setitem(sys.modules, "solutionspacescanner._version", None)
    monkeypatch.setattr(metadata, "version", lambda name: "9.9.9")
    assert package_metadata._resolve_version() == "9.9.9"


def test_falls_back_to_versioningit_for_a_source_checkout(monkeypatch: pytest.MonkeyPatch) -> None:
    seen = {}

    def fake_get_version(path: str) -> str:
        seen["path"] = path
        return "8.8.8"

    monkeypatch.setitem(sys.modules, "solutionspacescanner._version", None)
    monkeypatch.setattr(metadata, "version", _raise_not_found)
    monkeypatch.setitem(sys.modules, "versioningit", types.SimpleNamespace(get_version=fake_get_version))

    assert package_metadata._resolve_version() == "8.8.8"

    # versioningit is pointed at the repository root (two directories above
    # the package in the src layout: <repo>/src/solutionspacescanner/)
    package_directory = os.path.dirname(solutionspacescanner.__file__)
    expected_root = os.path.join(package_directory, os.pardir, os.pardir)
    assert os.path.normpath(seen["path"]) == os.path.normpath(expected_root)


def test_fails_loudly_if_no_source_works(monkeypatch: pytest.MonkeyPatch) -> None:
    def broken_get_version(path: str) -> str:
        raise RuntimeError("not a git repository")

    monkeypatch.setitem(sys.modules, "solutionspacescanner._version", None)
    monkeypatch.setattr(metadata, "version", _raise_not_found)
    monkeypatch.setitem(sys.modules, "versioningit", types.SimpleNamespace(get_version=broken_get_version))

    with pytest.raises(RuntimeError):
        package_metadata._resolve_version()
