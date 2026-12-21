"""The exception classes, their hierarchy and the `.hint` attribute; and fetch() from an installed copy, offline."""

from __future__ import annotations

import pytest

import ptmlink


def test_error_hierarchy():
    assert issubclass(ptmlink.PtmlinkError, Exception)
    for cls in (ptmlink.InputError, ptmlink.DataError, ptmlink.FetchError, ptmlink.BundleError):
        assert issubclass(cls, ptmlink.PtmlinkError), cls.__name__
    assert issubclass(ptmlink.PtmlinkWarning, UserWarning)


def test_input_error_for_a_missing_sites_file(run, tmp_path):
    with pytest.raises(ptmlink.InputError, match="cannot read") as info:
        run(tmp_path / "no_such_sites.csv")
    assert isinstance(info.value, ptmlink.PtmlinkError)
    assert isinstance(info.value.hint, str) and info.value.hint


def test_data_error_for_a_library_folder_that_is_not_one(tmp_path, cache_dir):
    with pytest.raises(ptmlink.DataError, match="Kinase Library folder") as info:
        ptmlink.fetch(from_installed=tmp_path / "nothing", cache=cache_dir)
    assert isinstance(info.value, ptmlink.PtmlinkError)
    assert isinstance(info.value.hint, str) and info.value.hint


def test_fetch_error_for_a_bad_version_is_refused_before_any_download(cache_dir):
    with pytest.raises(ptmlink.FetchError, match="bad version") as info:
        ptmlink.fetch(version="not a version!", cache=cache_dir)
    assert isinstance(info.value.hint, str) and info.value.hint


def test_bundle_error_for_a_folder_that_is_not_a_bundle(tmp_path):
    with pytest.raises(ptmlink.BundleError) as info:
        ptmlink.read(tmp_path)
    assert isinstance(info.value, ptmlink.PtmlinkError)
    assert info.value.hint is None or isinstance(info.value.hint, str)


def test_hint_carries_what_to_do_when_there_is_something_to_say(run, tmp_path):
    # PtmlinkError has a class-level default of None, so the attribute always exists: check the value.
    with pytest.raises(ptmlink.InputError) as info:
        run(tmp_path / "missing.csv")
    assert isinstance(info.value.hint, str) and info.value.hint.strip()


def test_hint_is_none_when_there_is_nothing_to_add(tmp_path):
    with pytest.raises(ptmlink.BundleError) as info:
        ptmlink.read(tmp_path)
    assert info.value.hint is None


def test_fetch_from_installed_copy_is_offline_and_reports_provenance(fake_kl, cache_dir):
    info = ptmlink.fetch(from_installed=fake_kl, cache=cache_dir)
    assert info["databases"] == str(fake_kl)
    assert info["source"] == "installed"
    assert info["licence"] == "CC BY-NC-SA 3.0"
    assert info["reused"] is True
    assert info["package"] == "kinase-library"
