import os
from collections.abc import Callable, Mapping
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Protocol

import pyarrow as pa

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

PathLike = str | os.PathLike[str]
Sites = PathLike | pa.Table | pa.RecordBatch | _DataFrame
Sequences = PathLike | Mapping[str, str] | pa.Table | _DataFrame | Any
Progress = Callable[[dict[str, Any]], None]

def score(
    sites: Sites,
    sequences: Sequences | None = None,
    library: PathLike | None = None,
    *,
    min_percentile: float | None = None,
    top_k: int | None = None,
    include_noncanonical: bool = False,
    parity: bool = True,
    out: PathLike | None = None,
    csv: bool = False,
    overwrite: bool = False,
    progress: Progress | None = None,
    threads: int | None = None,
    verify: bool = False,
    cache: PathLike | None = None,
    library_version: str = ...,
) -> pa.Table: ...
def fetch(
    version: str = ...,
    cache: PathLike | None = None,
    from_installed: PathLike | None = None,
    force: bool = False,
    progress: Progress | None = None,
) -> dict[str, Any]: ...

@dataclass(frozen=True)
class LinksBundle:
    links: pa.Table
    edges: pa.Table
    sites: pa.Table
    manifest: dict[str, Any]
    path: Path

def read(dir: PathLike) -> LinksBundle: ...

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

def check(dir: PathLike) -> CheckReport: ...
