"""Stub of the compiled module ``ptmlink._ptmlink`` (ptmlink-py/src/lib.rs). The public API is ``ptmlink/__init__.pyi``.

The signatures follow the ``#[pyo3(signature)]`` of each function; keep them in step with lib.rs (stubtest checks them).
"""

from collections.abc import Callable
from typing import Any

__all__ = [
    "__version__",
    "PtmlinkError",
    "InputError",
    "DataError",
    "FetchError",
    "BundleError",
    "run_score",
    "run_context",
    "run_fetch",
    "run_fetch_calibration",
    "run_check",
]

__version__: str

class PtmlinkError(Exception):
    hint: str | None

class InputError(PtmlinkError): ...
class DataError(PtmlinkError): ...
class FetchError(PtmlinkError): ...
class BundleError(PtmlinkError): ...

def run_score(
    sites: str,
    sites_label: str | None,
    sequences: str | None,
    sequences_label: str | None,
    library: str | None,
    library_version: str,
    cache: str | None,
    out: str,
    min_percentile: float | None,
    top_k: int | None,
    include_noncanonical: bool,
    parity: bool,
    csv: bool,
    overwrite: bool,
    verify: bool,
    threads: int | None,
    progress: Callable[[dict[str, Any]], None] | None,
    omnipath: str | None,
    string_links: str | None,
    string_aliases: str | None,
    string_threshold: int | None,
    rwr: tuple[float, float, int] | None,
    string_known: str | None,
    expressed: str | None,
    expressed_label: str | None,
    calibration: str | None,
) -> dict[str, Any]: ...
def run_context(
    bundle: str,
    out: str,
    overwrite: bool,
    omnipath: str | None,
    string_links: str | None,
    string_aliases: str | None,
    string_threshold: int | None,
    rwr: tuple[float, float, int] | None,
    string_known: str | None,
    threads: int | None,
    progress: Callable[[dict[str, Any]], None] | None,
) -> dict[str, Any]: ...
def run_calibrate(
    links: list[str],
    curated: str,
    out: str,
    folds: int,
    inner_folds: int,
    seed: int,
    lambdas: tuple[float, float, int],
    percentile_clip: float,
    class_weighting: str,
    isotonic: str,
    overwrite: bool,
    allow_truncated: bool,
    threads: int | None,
    progress: Callable[[dict[str, Any]], None] | None,
    mask_curated: str | None,
    omnipath: str | None,
    string_links: str | None,
    string_aliases: str | None,
    string_threshold: int | None,
    rwr: tuple[float, float, int] | None,
    string_known: str | None,
) -> dict[str, Any]: ...
def run_fetch(
    version: str,
    cache: str | None,
    from_installed: str | None,
    force: bool,
    progress: Callable[[dict[str, Any]], None] | None,
) -> dict[str, Any]: ...
def run_fetch_calibration(
    version: str | None,
    cache: str | None,
    sha256: str | None,
    from_file: str | None,
    force: bool,
    progress: Callable[[dict[str, Any]], None] | None,
) -> dict[str, Any]: ...
def run_check(dir: str, calibration: str | None) -> tuple[bool, list[tuple[str, str, str]]]: ...
