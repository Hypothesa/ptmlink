import os
from collections.abc import Callable, Iterable, Mapping
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Protocol

import pandas as pd
import pyarrow as pa

__all__ = [
    "BundleError",
    "CheckReport",
    "DataError",
    "FetchError",
    "Finding",
    "InputError",
    "LinksBundle",
    "PtmlinkError",
    "PtmlinkWarning",
    "__version__",
    "calibrate",
    "check",
    "context",
    "fetch",
    "fetch_calibration",
    "read",
    "score",
]
__version__: str
DEFAULT_LIBRARY_VERSION: str
MANIFEST_METADATA_KEY: bytes

class PtmlinkError(Exception):
    hint: str | None

class InputError(PtmlinkError): ...
class DataError(PtmlinkError): ...
class FetchError(PtmlinkError): ...
class BundleError(PtmlinkError): ...
class PtmlinkWarning(UserWarning): ...

class _DataFrame(Protocol):
    columns: Any
    def __len__(self) -> int: ...

_PathLike = str | os.PathLike[str]
_Sites = _PathLike | pa.Table | pa.RecordBatch | _DataFrame
_Sequences = _PathLike | Mapping[str, str] | pa.Table | _DataFrame | Any
_Progress = Callable[[dict[str, Any]], None]
_Rwr = tuple[float, float, int] | Mapping[str, float]
_Expressed = _PathLike | Iterable[str] | pa.Array | pa.ChunkedArray

def score(
    sites: _Sites,
    sequences: _Sequences | None = None,
    library: _PathLike | None = None,
    *,
    min_percentile: float | None = None,
    top_k: int | None = None,
    include_noncanonical: bool = False,
    parity: bool = True,
    out: _PathLike | None = None,
    csv: bool = False,
    overwrite: bool = False,
    progress: _Progress | None = None,
    threads: int | None = None,
    verify: bool = False,
    cache: _PathLike | None = None,
    library_version: str = ...,
    omnipath: _PathLike | None = None,
    string_links: _PathLike | None = None,
    string_aliases: _PathLike | None = None,
    string_threshold: int | None = None,
    rwr: _Rwr | None = None,
    string_known: _PathLike | None = None,
    expressed: _Expressed | None = None,
    calibration: _PathLike | None = None,
) -> pa.Table: ...
def calibrate(
    links: _PathLike | Iterable[_PathLike],
    curated: _PathLike,
    out: _PathLike,
    *,
    lambdas: tuple[float, float, int],
    percentile_clip: float,
    folds: int = 5,
    inner_folds: int = 3,
    seed: int = 1,
    class_weighting: str = "none",
    isotonic: str = "auto",
    overwrite: bool = False,
    allow_truncated: bool = False,
    progress: _Progress | None = None,
    threads: int | None = None,
    mask_curated: str | None = None,
    omnipath: _PathLike | None = None,
    string_links: _PathLike | None = None,
    string_aliases: _PathLike | None = None,
    string_threshold: int | None = None,
    rwr: tuple[float, float, int] | Mapping[str, float] | None = None,
    string_known: _PathLike | None = None,
) -> dict[str, Any]: ...
def context(
    bundle: _PathLike,
    *,
    omnipath: _PathLike | None = None,
    string_links: _PathLike | None = None,
    string_aliases: _PathLike | None = None,
    string_threshold: int | None = None,
    rwr: _Rwr | None = None,
    string_known: _PathLike | None = None,
    out: _PathLike | None = None,
    overwrite: bool = False,
    progress: _Progress | None = None,
    threads: int | None = None,
) -> pa.Table: ...
def fetch(
    version: str = ...,
    cache: _PathLike | None = None,
    from_installed: _PathLike | None = None,
    force: bool = False,
    progress: _Progress | None = None,
) -> dict[str, Any]: ...

def fetch_calibration(
    version: str | None = None,
    cache: _PathLike | None = None,
    sha256: str | None = None,
    from_file: _PathLike | None = None,
    force: bool = False,
    progress: _Progress | None = None,
) -> dict[str, Any]: ...

@dataclass(frozen=True)
class LinksBundle:
    links: pa.Table
    edges: pa.Table
    sites: pa.Table
    manifest: dict[str, Any]
    path: Path
    def scores(self) -> pd.DataFrame: ...
    def unmapped(self) -> pd.DataFrame: ...
    def licences(self) -> pd.DataFrame: ...
    def context(self) -> pd.DataFrame: ...

def read(dir: _PathLike) -> LinksBundle: ...

@dataclass(frozen=True)
class Finding:
    severity: str
    code: str
    message: str

@dataclass(frozen=True)
class CheckReport:
    ok: bool
    findings: tuple[Finding, ...]
    def __bool__(self) -> bool: ...

def check(dir: _PathLike, calibration: _PathLike | None = None) -> CheckReport: ...
