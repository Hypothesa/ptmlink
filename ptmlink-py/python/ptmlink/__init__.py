"""ptmlink: link each PTM site to the enzymes likely to modify it.

Version 0.1 scores sites against the Kinase Library motif matrices and writes a result bundle (links, edges, sites,
manifest). Version 0.2 adds network context: with a network (OmniPath through a ptmweave network folder, and/or STRING
v12) every link also gets the context columns of a random walk with restart from the kinase to the site's protein
(:func:`score` with ``omnipath=...``, or :func:`context` on an existing bundle), and an expression gate: with
``expressed=...`` (the proteins detected in the study; detected phosphosites are not evidence of expression of the
kinase) every link also gets a ``gate`` flag. The scoring runs in Rust with the GIL released; this module converts inputs, forwards progress and reads
the results back as pyarrow tables.

How the tables reach Python. The Rust side always writes a normal bundle (``links.parquet`` and the other files, into
``out`` or into a temporary folder), and this module reads ``links.parquet`` with ``pyarrow.parquet``. That is one
code path for the CLI and Python, the table is exactly what the bundle holds (types, nullability, nulls), and no
Arrow C-data FFI or extra Rust-side Arrow dependency is needed (the ``arrow`` crate's ``pyarrow`` feature builds
against its own pyo3 release, not 0.30). The price is one local parquet round trip, which is small next to scoring.

The links derive from the Kinase Library (CC BY-NC-SA 3.0: non-commercial, share-alike, attribution); the licence is
recorded in every manifest.
"""

from __future__ import annotations

import csv as _csv
import json as _json
import os as _os
import tempfile as _tempfile
import warnings as _warnings
from collections.abc import Callable, Iterable, Mapping
from dataclasses import dataclass
from pathlib import Path as _Path
from typing import TYPE_CHECKING, Any

from . import _ptmlink
from ._ptmlink import (
    BundleError,
    DataError,
    FetchError,
    InputError,
    PtmlinkError,
    __version__,
)

if TYPE_CHECKING:  # pragma: no cover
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

DEFAULT_LIBRARY_VERSION = "1.8.0"
"""The ``kinase-library`` version ptmlink is checked against (the parity target)."""

MANIFEST_METADATA_KEY = b"ptmlink.manifest"
"""Key of the table's schema metadata that holds the run's ``manifest.json`` (text) when ``score`` built the table."""


class PtmlinkWarning(UserWarning):
    """Something a run did that the caller should know: sites that could not be scored, library warnings."""


def _pa():
    try:
        import pyarrow
        import pyarrow.csv  # noqa: F401
        import pyarrow.parquet  # noqa: F401
    except ImportError as e:  # pragma: no cover - pyarrow is a declared dependency
        raise PtmlinkError(f"pyarrow is required: {e}") from e
    return pyarrow


def _pandas(what: str):
    """pandas, an optional extra, imported only by the methods that return a DataFrame."""
    try:
        import pandas
    except ImportError as e:
        raise PtmlinkError(f"pandas is required for {what}: pip install 'ptmlink[pandas]'") from e
    return pandas


_ID_COLUMNS = ("site_id", "enzyme_id", "enzyme_gene", "matrix", "kin_type", "input_row")
_SCORE_COLUMNS = ("log2_score", "percentile", "rank_percentile", "rank_score", "probability")
_CONTEXT_COLUMNS = ("context_omnipath", "context_omnipath_dc", "context_string", "context_string_dc")
_CITATION_FIELDS = ("authors", "title", "journal", "year", "volume", "pages", "doi")
_LICENCE_COLUMNS = ("kind", "name", "licence", "note", "flag", "url", *_CITATION_FIELDS)


def _json_text(value: Any) -> str:
    return _json.dumps(value, sort_keys=True, ensure_ascii=False)


def _licence_rows(manifest: dict[str, Any]) -> list[dict[str, Any]]:
    """One dict per term or citation the manifest states, in the order of :meth:`LinksBundle.licences`."""
    rows: list[dict[str, Any]] = []

    def add(kind: str, **fields: Any) -> None:
        rows.append({"kind": kind, **fields})

    block = manifest["licences"]
    for licence in block["licences"]:
        add("licence", licence=licence)
    for flag in ("non_commercial", "no_redistribution"):
        add("flag", name=flag, flag=block[flag])
    for note in block["notes"]:
        add("note", note=note)
    for item in block["inputs"]:
        add("input", name=item["name"], licence=item["licence"], note=item["note"])
    library = manifest["inputs"]["library"]
    add("library", name=library["package"], licence=library["licence"], url=library["url"])
    for citation in manifest["citations"]:
        add("citation", **{k: citation[k] for k in _CITATION_FIELDS})

    def network(prefix: str, name: str, net: dict[str, Any]) -> None:
        add(f"{prefix}network", name=name, licence=net.get("licence"), url=net.get("licence_url"), note=net.get("credit"))
        for change in net.get("changes") or []:
            add(f"{prefix}network_change", name=name, note=change)
        if net.get("licences_block") is not None:
            add(f"{prefix}network_licences_block", name=name, note=_json_text(net["licences_block"]))

    for name, net in ((manifest.get("context") or {}).get("networks") or {}).items():
        if net is not None:
            network("", name, net)

    terms = (manifest.get("calibration") or {}).get("licence")
    if terms is not None:
        attribution = terms.get("attribution") or {}
        add("calibration", name="calibration", licence=terms.get("licence"), note=attribution.get("text"))
        for citation in attribution.get("citations") or []:
            add("calibration_citation", **{k: citation.get(k) for k in _CITATION_FIELDS})
        for name in ("omnipath", "string"):
            if terms.get(name) is not None:
                network("calibration_", name, terms[name])
        for resource in terms.get("curated_resources") or []:
            for licence in resource.get("licences") or [None]:
                add(
                    "calibration_resource",
                    name=resource.get("source_db"),
                    licence=licence,
                    note=_json_text(resource),
                    flag=resource.get("licence_unknown"),
                )
        if "no_redistribution" in terms:
            add("calibration_flag", name="no_redistribution", flag=terms["no_redistribution"])
        if terms.get("not_for_redistribution_inside_crate") is not None:
            add("calibration_note", note=terms["not_for_redistribution_inside_crate"])
        for warning in terms.get("warnings") or []:
            add("calibration_warning", note=warning)
    return rows


def _table_of(obj: Any, what: str) -> "pa.Table | None":
    """A pyarrow table for a pyarrow Table / RecordBatch or a pandas DataFrame; None for anything else."""
    pa = _pa()
    if isinstance(obj, pa.Table):
        return obj
    if isinstance(obj, pa.RecordBatch):
        return pa.Table.from_batches([obj])
    if hasattr(obj, "columns") and hasattr(obj, "iloc"):  # a pandas DataFrame, without importing pandas
        try:
            return pa.Table.from_pandas(obj, preserve_index=False)
        except (pa.ArrowException, TypeError, ValueError) as e:
            raise InputError(f"{what}: the DataFrame cannot be converted to an Arrow table: {e}") from e
    return None


def _prepare_sites(sites: Any, tmp: _Path) -> tuple[_Path, str | None]:
    """The path of the sites file and the label for the manifest (None: the path itself)."""
    if isinstance(sites, (str, _os.PathLike)):
        return _Path(sites), None
    table = _table_of(sites, "sites")
    if table is None:
        raise InputError(
            f"sites: expected a path, a pandas DataFrame or a pyarrow Table, got {type(sites).__name__}"
        )
    import pyarrow.parquet as pq

    path = tmp / "sites.parquet"
    try:
        pq.write_table(table, path)
    except _pa().ArrowException as e:
        raise InputError(f"sites: the table cannot be written as parquet: {e}") from e
    return path, f"in-memory table ({type(sites).__name__})"


def _prepare_sequences(seqs: Any, tmp: _Path) -> tuple[_Path | None, str | None]:
    if seqs is None:
        return None, None
    if isinstance(seqs, (str, _os.PathLike)):
        return _Path(seqs), None
    path = tmp / "sequences.csv"
    if hasattr(seqs, "items") and not hasattr(seqs, "columns"):  # a dict, a Mapping or a pandas Series
        items = seqs.items()
        with open(path, "w", newline="", encoding="utf-8") as fh:
            w = _csv.writer(fh)
            w.writerow(["uniprot", "sequence"])
            for acc, seq in items:
                if not isinstance(acc, str) or not isinstance(seq, str):
                    raise InputError(
                        "sequences: a mapping needs accession strings as keys and sequence strings as values"
                    )
                w.writerow([acc, seq])
        return path, f"in-memory sequences ({type(seqs).__name__})"
    table = _table_of(seqs, "sequences")
    if table is None:
        raise InputError(
            "sequences: expected a path, a dict or pandas Series (accession -> sequence), "
            f"or a table with uniprot and sequence columns, got {type(seqs).__name__}"
        )
    import pyarrow.csv as pacsv

    pacsv.write_csv(table, path)
    return path, f"in-memory sequences ({type(seqs).__name__})"


def score(
    sites: Any,
    sequences: Any = None,
    library: str | _os.PathLike[str] | None = None,
    *,
    min_percentile: float | None = None,
    top_k: int | None = None,
    include_noncanonical: bool = False,
    parity: bool = True,
    out: str | _os.PathLike[str] | None = None,
    csv: bool = False,
    overwrite: bool = False,
    progress: Callable[[dict[str, Any]], None] | None = None,
    threads: int | None = None,
    verify: bool = False,
    cache: str | _os.PathLike[str] | None = None,
    library_version: str = DEFAULT_LIBRARY_VERSION,
    omnipath: str | _os.PathLike[str] | None = None,
    string_links: str | _os.PathLike[str] | None = None,
    string_aliases: str | _os.PathLike[str] | None = None,
    string_threshold: int | None = None,
    rwr: tuple[float, float, int] | Mapping[str, float] | None = None,
    string_known: str | _os.PathLike[str] | None = None,
    expressed: Any = None,
    calibration: str | _os.PathLike[str] | None = None,
) -> "pa.Table":
    """Score PTM sites against the Kinase Library and return the links.

    Parameters
    ----------
    sites : str, os.PathLike, pandas.DataFrame or pyarrow.Table
        The sites: a ``.csv``, ``.tsv`` or ``.parquet`` file, or the same table in memory. Columns are those of
        ``ptmlink inspect`` (``uniprot``, ``residue``, ``position`` and optionally ``ptm``; or ``site_id``; or
        ``window``). A table given in memory is written to a temporary parquet file for the run.
    sequences : str, os.PathLike, dict, pandas.Series, pandas.DataFrame or pyarrow.Table, optional
        Canonical sequences: a UniProt FASTA or a mapping table (``uniprot``, ``sequence``), or a dict / Series of
        accession to sequence, or a table with those columns. Needed for every sites shape but ``window``.
    library : str or os.PathLike, optional
        The Kinase Library ``databases/`` folder. Default: the copy :func:`fetch` put in ``cache``.
    min_percentile : float, optional
        Keep links with percentile greater than or equal to this value (0 to 100).
    top_k : int, optional
        Keep at most this many links per site (the best by percentile, then log2 score).
    include_noncanonical : bool, default False
        Also score the non-canonical tyrosine matrices.
    parity : bool, default True
        Reproduce the ``kinase-library`` batch route's rounding (the parity mode).
    out : str or os.PathLike, optional
        Also write the result bundle (``links.parquet``, ``edges.parquet``, ``sites.csv``, ``manifest.json``) to
        this folder. Without it the bundle is built in a temporary folder that is removed, and the manifest is
        attached to the returned table (see below).
    csv : bool, default False
        With ``out``, also write ``links.csv``.
    overwrite : bool, default False
        With ``out``, replace the files of an earlier bundle in a non-empty folder.
    progress : callable, optional
        Called as ``progress({"stage": str, "done": int, "total": int | None})`` on the calling thread, with the GIL
        held, once before the first chunk and after every chunk. An exception it raises (or Ctrl-C) stops the run;
        the exception is re-raised and no ``manifest.json`` is written.
    threads : int, optional
        Worker threads for this call (default: one per core).
    verify : bool, default False
        Rebuild the compact library cache and compare it with the stored one before use.
    cache : str or os.PathLike, optional
        Cache folder for the fetched library and the compact cache (default: ``PTMLINK_CACHE``, else the platform
        folder).
    library_version : str, default "1.8.0"
        Version of the fetched copy to look for when ``library`` is not given.
    omnipath : str or os.PathLike, optional
        A ptmweave network folder (the OmniPath network): ``manifest.json`` with ``nodes`` and ``edges`` as parquet or
        csv. With any network, the links get the four context columns (see below) and ``rwr`` is required.
    string_links, string_aliases : str or os.PathLike, optional
        The STRING v12 human links and aliases files as downloaded (``.txt`` or ``.txt.gz``); both are needed, and
        ``string_threshold``. ptmlink never downloads a network.
    string_threshold : int, optional
        Keep STRING links with ``combined_score >= string_threshold`` (0 to 1000). No default: it is chosen on
        training folds in the calibration phase.
    rwr : tuple (restart, tol, max_iter) or dict with those keys, optional
        The random walk with restart: restart probability in (0, 1], L1 tolerance, and the most iterations. No
        defaults, for the same reason as the threshold. Required with a network.
    string_known : str or os.PathLike, optional
        A strict one-column (``uniprot``) list of UniProt accessions, for example the reviewed human proteome, that
        chooses between the accessions of a STRING id that has several. An id with one accession never needs it. With
        it the known set is this list plus the kinome; without it, the kinome plus the accessions of ``sequences``.
        Needs STRING. The manifest records the mapping coverage and the known set.
    expressed : str, os.PathLike, iterable of str, pandas.Series or pyarrow.Array, optional
        The expression gate: the proteins **detected in the study** (for example a total proteome), as UniProt
        accessions: a file with one column ``uniprot`` (``.csv``, ``.tsv``, ``.txt`` or ``.parquet``), or the
        accessions in memory. Adds the nullable boolean column ``gate`` (below). **Detected phosphosites are not
        evidence of expression of the kinase**: do not pass the proteins of the sites table. The input is strict:
        every accession must be canonical (``-1`` accepted and stripped: the protein rule; a *site* on ``-1`` is refused), a file with any other column is an error, a list
        with an invalid accession is refused with its lines, duplicates are merged and counted, and an empty list is
        refused. The gate is a flag, not a filter: no link is dropped.
    calibration : str or os.PathLike, optional
        A ``calibration.json`` written by :func:`calibrate` (or the released one): the links get a last nullable
        float64 column ``probability``, and in ``edges.parquet`` the edge ``score`` becomes the probability with
        ``score_kind`` ``probability`` (the edge of a pair is the link with the highest probability). The run is
        **refused** (``InputError`` listing every difference) when the calibration's Kinase Library version or sdist
        sha256, network files and versions, walk parameters, scoring mode or feature set (which of omnipath, string and
        the gate this run has; it must be equal) do not match. A link with no percentile or no log2 score has a null
        probability; a link with a missing context or gate uses the recorded imputation and missing indicator, and
        both are counted in the manifest's ``calibration`` block. The calibration is derived from the Kinase Library
        (CC BY-NC-SA 3.0) and from its curated pairs' licences; it is not part of this package.

    Returns
    -------
    pyarrow.Table
        One row per kept (site, enzyme) pair with the columns of ``schema/links.schema.json``: ``site_id``,
        ``enzyme_id``, ``enzyme_gene``, ``matrix``, ``kin_type``, ``log2_score``, ``percentile``,
        ``rank_percentile``, ``rank_score``, ``input_row``. A value that does not exist is null, never zero. With a
        network, four more nullable float64 columns follow: ``context_omnipath``, ``context_omnipath_dc``,
        ``context_string``, ``context_string_dc`` (the random-walk probability from the kinase to the site's protein,
        and the same divided by the protein's stationary probability; null where the kinase or the protein is not in
        the network or the site has no UniProt accession, and null in both columns of a network that was not given;
        the manifest counts each reason per network). With ``expressed``, a last nullable boolean column ``gate``
        follows: true when the link's ``enzyme_id`` is in the list, false when it is not, null when the link has no
        kinase accession (the manifest's ``gate`` block counts all three). With ``calibration``, a last nullable float64
        column ``probability`` follows (null for a link with no percentile or no log2 score). The run's ``manifest.json`` text is in
        ``table.schema.metadata[b"ptmlink.manifest"]``. Use ``.to_pandas()`` for a DataFrame.

    Raises
    ------
    InputError
        The sites, the sequences or an option cannot be used.
    DataError
        The Kinase Library folder or the compact cache is missing or unusable.
    BundleError
        The ``out`` folder cannot be used or written.
    PtmlinkError
        Anything else the run reports (the base class of all of the above). The exception's ``hint`` attribute says
        what to do, when there is something to say.

    Warns
    -----
    PtmlinkWarning
        When sites could not be scored (with the reasons and counts) and for library warnings. Every site is
        accounted for in ``sites.csv`` of the bundle.

    Notes
    -----
    The GIL is released while the core scores. The links derive from the Kinase Library (CC BY-NC-SA 3.0:
    non-commercial, share-alike, attribution).
    """
    pa = _pa()
    import pyarrow.parquet as pq

    with _tempfile.TemporaryDirectory(prefix="ptmlink-") as tmp_name:
        tmp = _Path(tmp_name)
        sites_path, sites_label = _prepare_sites(sites, tmp)
        seq_path, seq_label = _prepare_sequences(sequences, tmp)
        expressed_path, expressed_label = _prepare_expressed(expressed, tmp)
        bundle = _Path(out) if out is not None else tmp / "bundle"
        info = _ptmlink.run_score(
            str(sites_path),
            sites_label,
            None if seq_path is None else str(seq_path),
            seq_label,
            None if library is None else _os.fspath(library),
            library_version,
            None if cache is None else _os.fspath(cache),
            str(bundle),
            min_percentile,
            top_k,
            include_noncanonical,
            parity,
            csv and out is not None,
            overwrite,
            verify,
            threads,
            progress,
            *_network_args(omnipath, string_links, string_aliases, string_threshold, rwr, string_known),
            None if expressed_path is None else str(expressed_path),
            expressed_label,
            None if calibration is None else _os.fspath(calibration),
        )
        try:
            table = pq.read_table(bundle / "links.parquet", memory_map=False)
            manifest_text = (bundle / "manifest.json").read_text(encoding="utf-8")
        except (OSError, pa.ArrowException) as e:
            raise BundleError(f"{bundle}: the bundle just written cannot be read back: {e}") from e
    metadata = dict(table.schema.metadata or {})
    metadata[MANIFEST_METADATA_KEY] = manifest_text.encode("utf-8")
    table = table.replace_schema_metadata(metadata)
    _warn_about(info)
    return table


def _prepare_expressed(expressed: Any, tmp: _Path) -> tuple[_Path | None, str | None]:
    """The path of the expressed list and the label for the manifest (None: the path itself).

    A path is used as it is (the Rust reader is strict about its layout). Accessions in memory (an iterable of strings,
    a pandas Series, a pyarrow Array) are written as the one-column file the reader wants; anything that is not a plain
    sequence of strings is refused here, so that a table of several columns is never silently cut to one.
    """
    if expressed is None:
        return None, None
    if isinstance(expressed, (str, _os.PathLike)):
        return _Path(expressed), None
    if hasattr(expressed, "columns") or hasattr(expressed, "column_names"):
        raise InputError(
            "expressed: a table has several columns; pass the one column of accessions (for example df['uniprot']), "
            "or a file with a single column `uniprot`"
        )
    if isinstance(expressed, Mapping):
        raise InputError("expressed: expected a path or an iterable of UniProt accessions, got a mapping")
    try:
        items = list(expressed.to_pylist() if hasattr(expressed, "to_pylist") else expressed)
    except TypeError as e:
        raise InputError(
            f"expressed: expected a path or an iterable of UniProt accessions, got {type(expressed).__name__}"
        ) from e
    path = tmp / "expressed.txt"
    with open(path, "w", encoding="utf-8", newline="") as fh:
        fh.write("uniprot\n")
        for i, acc in enumerate(items, start=1):
            if not isinstance(acc, str):
                raise InputError(f"expressed: item {i} is {acc!r}, not a UniProt accession string")
            if "," in acc or "\t" in acc or "\n" in acc or "\r" in acc:
                raise InputError(f"expressed: item {i} ({acc!r}) is not a UniProt accession")
            fh.write(acc + "\n")
    return path, f"in-memory accessions ({type(expressed).__name__})"


def _rwr_tuple(rwr: Any) -> tuple[float, float, int] | None:
    """``(restart, tol, max_iter)`` from a tuple or a dict with those keys."""
    if rwr is None:
        return None
    if hasattr(rwr, "keys"):
        missing = [k for k in ("restart", "tol", "max_iter") if k not in rwr]
        extra = [k for k in rwr if k not in ("restart", "tol", "max_iter")]
        if missing or extra:
            raise InputError(
                f"rwr: a dict needs the keys restart, tol and max_iter (missing {missing}, unexpected {extra})"
            )
        rwr = (rwr["restart"], rwr["tol"], rwr["max_iter"])
    try:
        restart, tol, max_iter = rwr
        return float(restart), float(tol), int(max_iter)
    except (TypeError, ValueError) as e:
        raise InputError("rwr: expected (restart, tol, max_iter) or a dict with those keys") from e


def _network_args(
    omnipath: Any, string_links: Any, string_aliases: Any, string_threshold: Any, rwr: Any, string_known: Any = None
) -> tuple:
    """The network arguments of the compiled functions, as paths and numbers."""

    def path(p: Any) -> str | None:
        return None if p is None else _os.fspath(p)

    if string_threshold is not None and (isinstance(string_threshold, bool) or not isinstance(string_threshold, int)):
        raise InputError(f"string_threshold: expected an integer from 0 to 1000, got {string_threshold!r}")
    if string_threshold is not None and not 0 <= string_threshold <= 1000:
        raise InputError(f"string_threshold: {string_threshold} is outside 0..=1000")
    return (path(omnipath), path(string_links), path(string_aliases), string_threshold, _rwr_tuple(rwr), path(string_known))


def _warn_about(info: dict[str, Any]) -> None:
    if info["sites_unused"]:
        reasons = ", ".join(f"{n} {r}" for r, n in sorted(info["unused"].items()))
        _warnings.warn(
            f"{info['sites_unused']} of {info['sites_input']} sites were not scored ({reasons}); "
            "every site is listed with its reason in sites.csv of the bundle (pass out=... to keep it)",
            PtmlinkWarning,
            stacklevel=3,
        )
    for w in info["warnings"]:
        _warnings.warn(w, PtmlinkWarning, stacklevel=3)


def context(
    bundle: str | _os.PathLike[str],
    *,
    omnipath: str | _os.PathLike[str] | None = None,
    string_links: str | _os.PathLike[str] | None = None,
    string_aliases: str | _os.PathLike[str] | None = None,
    string_threshold: int | None = None,
    rwr: tuple[float, float, int] | Mapping[str, float] | None = None,
    string_known: str | _os.PathLike[str] | None = None,
    out: str | _os.PathLike[str] | None = None,
    overwrite: bool = False,
    progress: Callable[[dict[str, Any]], None] | None = None,
    threads: int | None = None,
) -> "pa.Table":
    """Add network context columns to the links of an existing bundle (the Python form of ``ptmlink context``).

    The bundle given is never changed. The new bundle (``links.parquet`` with the four context columns, copies of
    ``edges.parquet`` and ``sites.csv``, and a ``manifest.json`` whose ``context.parent`` records the sha256 of the
    parent's manifest and outputs) is written to ``out``, or to a temporary folder that is removed when ``out`` is
    not given. The values equal those of ``score(..., omnipath=..., rwr=...)`` on the same inputs.

    Parameters
    ----------
    bundle : str or os.PathLike
        A bundle written by :func:`score` (or ``ptmlink score``) without network context. It must pass :func:`check`.
    omnipath, string_links, string_aliases, string_threshold, rwr, string_known
        As in :func:`score`; at least one network, and ``rwr`` (no default) are required.
    out : str or os.PathLike, optional
        The folder of the new bundle.
    overwrite : bool, default False
        Replace the files of an earlier bundle in a non-empty ``out``.
    progress : callable, optional
        As in :func:`score` (stages ``context`` for the walks and ``write``).
    threads : int, optional
        Worker threads for this call.

    Returns
    -------
    pyarrow.Table
        The links with the context columns; the new manifest text is in ``table.schema.metadata[b"ptmlink.manifest"]``.

    Raises
    ------
    InputError
        No network, missing parameters, a bundle that does not pass the check or already has context, or unusable
        network files.
    BundleError
        The output folder cannot be used or written.
    """
    pa = _pa()
    import pyarrow.parquet as pq

    with _tempfile.TemporaryDirectory(prefix="ptmlink-") as tmp_name:
        target = _Path(out) if out is not None else _Path(tmp_name) / "bundle"
        info = _ptmlink.run_context(
            _os.fspath(bundle),
            str(target),
            overwrite,
            *_network_args(omnipath, string_links, string_aliases, string_threshold, rwr, string_known),
            threads,
            progress,
        )
        try:
            table = pq.read_table(target / "links.parquet", memory_map=False)
            manifest_text = (target / "manifest.json").read_text(encoding="utf-8")
        except (OSError, pa.ArrowException) as e:
            raise BundleError(f"{target}: the bundle just written cannot be read back: {e}") from e
    metadata = dict(table.schema.metadata or {})
    metadata[MANIFEST_METADATA_KEY] = manifest_text.encode("utf-8")
    for w in info.get("warnings", []):
        _warnings.warn(w, PtmlinkWarning, stacklevel=2)
    return table.replace_schema_metadata(metadata)


def calibrate(
    links: str | _os.PathLike[str] | Iterable[str | _os.PathLike[str]],
    curated: str | _os.PathLike[str],
    out: str | _os.PathLike[str],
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
    progress: Callable[[dict[str, Any]], None] | None = None,
    threads: int | None = None,
    mask_curated: str | None = None,
    omnipath: str | _os.PathLike[str] | None = None,
    string_links: str | _os.PathLike[str] | None = None,
    string_aliases: str | _os.PathLike[str] | None = None,
    string_threshold: int | None = None,
    rwr: tuple[float, float, int] | Mapping[str, float] | None = None,
    string_known: str | _os.PathLike[str] | None = None,
) -> dict[str, Any]:
    """Fit a calibration: a probability per link from curated kinase-site pairs (the Python form of ``ptmlink calibrate``).

    Writes ``calibration.json`` and ``report.md`` (aggregate metrics only, no per-link Kinase Library value) to ``out``
    and returns a summary. The calibration is derived from the Kinase Library (CC BY-NC-SA 3.0) and from the curated
    pairs' own licences: **never put it into a package, a wheel or a git repository of BSD code**; it is distributed
    separately, and ``score(..., calibration=...)`` applies it.

    Parameters
    ----------
    links : str, os.PathLike or iterable of them
        Links bundle folders that carry the context (and gate) columns: :func:`score` with a network (and ``out=``), or
        :func:`context`. All of them must pass :func:`check` and must have been made the same way (library, scoring
        mode, networks and their files, walk parameters, gate); the differences are listed, else the call raises.
    curated : str or os.PathLike
        The curated pairs: a ``.csv``, ``.tsv`` or ``.parquet`` table with exactly the columns ``source_id`` (kinase
        accession), ``target_id`` (site id), ``evidence_class`` (``curated``; other rows are counted and skipped),
        ``source_db``, ``reference`` and optionally ``licence``. Any other column is an error. Positives are the links
        whose (enzyme, site) is a curated pair; negatives are the other links of the same site and kinase type (a
        **closed-world assumption**: some are true substrates nobody has curated, so probabilities are lower bounds).
        Sites with no positive are not used and are counted.
    out : str or os.PathLike
        Output folder (``calibration.json``, ``report.md``).
    lambdas : tuple (min, max, n)
        The log-spaced grid of the L2 penalty. **Required, no default**: it is a modelling decision recorded in the file.
    percentile_clip : float
        Clip ``c`` in (0, 0.5) of the percentile before its logit. **Required, no default.**
    folds : int, default 5
        Outer folds of both splits: whole kinases held out (the primary split) and whole substrate proteins.
    inner_folds : int, default 3
        Inner folds that choose lambda, the raw or degree-corrected context of each network and the isotonic step, on
        the training groups only (never on a held-out fold).
    seed : int, default 1
        Seed of every shuffle: the same inputs and seed give the same ``calibration.json`` except ``created``.
    class_weighting : {"none", "balanced"}, default "none"
        Row weights in the fits.
    isotonic : {"auto", "off"}, default "auto"
        The isotonic step: chosen by the inner folds, or never.
    overwrite : bool, default False
        Replace ``calibration.json`` and ``report.md`` in a non-empty ``out``.
    allow_truncated : bool, default False
        Accept links bundles that were scored with ``min_percentile`` or ``top_k`` (refused by default: their negatives
        are truncated, so the base rate, the intercept and the metrics are biased). ``calibration.json`` records it.
    progress : callable, optional
        As in :func:`score` (stages ``read`` for the bundles and ``calibrate`` for the folds).
    threads : int, optional
        Worker threads for this call.
    mask_curated : {None, "held-out", "all"}, default None
        The Python form of ``--mask-curated``: take the direct edge between a curated pair's kinase and its protein out
        of the context networks, so that the context cannot encode the label. ``"held-out"`` masks the pairs being
        evaluated in each outer fold (the stored model is still fitted on unmasked rows), ``"all"`` masks every curated
        pair, in training too. None (the default) masks nothing; the metrics of a model with context are then not clean
        estimates. ``calibration.json`` records it in ``mask``.
    omnipath, string_links, string_aliases, string_threshold, rwr, string_known
        Only with ``mask_curated``: the same network files and walk parameters as the bundles were made with, as in
        :func:`score`. Giving one without ``mask_curated`` raises.

    Returns
    -------
    dict
        ``out``, ``calibration`` and ``report`` (paths), ``rows``, ``positives``, ``negatives``, ``sites_used``,
        ``sites_without_positive``, ``kinases``, ``proteins``, ``context_variants`` (network to ``"raw"`` or ``"dc"``,
        chosen on the training folds), ``lambda``, ``isotonic`` and, for ``kinase`` and ``protein`` splits, the pooled
        out-of-fold ``folds``, ``n``, ``n_positive``, ``auroc``, ``auprc`` (a random scorer's is the share of
        positives), ``brier`` and ``log_loss``; and ``warnings``.

    Raises
    ------
    InputError
        Unusable bundles (not intact, made differently, no curated pair among the links), a curated file with an unknown
        or missing column, too few kinases for the folds, or bad options.
    BundleError
        The output folder cannot be used or written.
    """
    if isinstance(links, (str, _os.PathLike)):
        links = [links]
    paths = [_os.fspath(p) for p in links]
    if isinstance(lambdas, (str, bytes)) or len(tuple(lambdas)) != 3:
        raise InputError("lambdas: expected (min, max, n)")
    lo, hi, n = lambdas
    try:
        grid = (float(lo), float(hi), int(n))
    except (TypeError, ValueError) as e:
        raise InputError("lambdas: expected (min, max, n) with numbers") from e
    return _ptmlink.run_calibrate(
        paths,
        _os.fspath(curated),
        _os.fspath(out),
        folds,
        inner_folds,
        seed,
        grid,
        float(percentile_clip),
        class_weighting,
        isotonic,
        overwrite,
        allow_truncated,
        threads,
        progress,
        mask_curated if mask_curated is None else str(mask_curated),
        *_network_args(omnipath, string_links, string_aliases, string_threshold, rwr, string_known),
    )


def fetch(
    version: str = DEFAULT_LIBRARY_VERSION,
    cache: str | _os.PathLike[str] | None = None,
    from_installed: str | _os.PathLike[str] | None = None,
    force: bool = False,
    progress: Callable[[dict[str, Any]], None] | None = None,
) -> dict[str, Any]:
    """Fetch the Kinase Library into the cache (or reuse an installed copy). The only function that uses the network.

    Parameters
    ----------
    version : str, default "1.8.0"
        Version of the ``kinase-library`` package on PyPI.
    cache : str or os.PathLike, optional
        Cache folder (default: ``PTMLINK_CACHE``, else the platform folder).
    from_installed : str or os.PathLike, optional
        Use this installed ``kinase_library`` package folder (or a ``databases/`` folder) instead of downloading. No
        network is used and nothing is copied.
    force : bool, default False
        Download again even if a complete copy is in the cache.
    progress : callable, optional
        Called as ``progress({"stage": "index" | "download" | "verify" | "extract", "done": int, "total": int | None})``.

    Returns
    -------
    dict
        ``databases`` (the folder to pass as ``library``), ``reused``, and the provenance: ``source``, ``package``,
        ``version``, ``url``, ``sha256``, ``path``, ``licence``, ``retrieved``, ``ptmlink_version``; ``cache``.

    Raises
    ------
    FetchError
        The download, its digest or the version failed.
    DataError
        ``from_installed`` is not a usable library folder.

    Notes
    -----
    The data is CC BY-NC-SA 3.0 and is never bundled with ptmlink; each user fetches their own copy.
    """
    return _ptmlink.run_fetch(
        version,
        None if cache is None else _os.fspath(cache),
        None if from_installed is None else _os.fspath(from_installed),
        force,
        progress,
    )


def fetch_calibration(
    version: str | None = None,
    cache: str | _os.PathLike[str] | None = None,
    sha256: str | None = None,
    from_file: str | _os.PathLike[str] | None = None,
    force: bool = False,
    progress: Callable[[dict[str, Any]], None] | None = None,
) -> dict[str, Any]:
    """Fetch the published calibration of a ptmlink release (or install a local file) into the cache.

    The file ``calibration-<version>.json`` is a GitHub release asset of ``bibymaths/ptmlink``; it is never part of the
    crate, the wheels or the repository. It is derived from Kinase Library scores (**CC BY-NC-SA 3.0**: non-commercial
    use only, attribution required, share-alike) and carries the terms of the curated resources it was fitted on; a
    :class:`PtmlinkWarning` says so on every call. The bytes are checked against the sha256 pinned in ptmlink (or
    ``sha256``) **before** anything is cached, then validated (format, model, ``generator.version``) and refused unless
    the licence block names CC BY-NC-SA 3.0. Nothing is published yet: the pin table is empty, and the call then fails
    asking you to fit your own with :func:`calibrate` or to pass ``sha256`` for a file you trust.

    Parameters
    ----------
    version : str, optional
        Release version (default: the version of this ptmlink; with ``from_file``, the file's ``generator.version``).
    cache : str or os.PathLike, optional
        Cache folder (default: ``PTMLINK_CACHE``, else the platform folder).
    sha256 : str, optional
        The digest the file must have (64 hex digits); takes the place of the pinned one.
    from_file : str or os.PathLike, optional
        Install this local ``calibration.json`` (no network, same checks) instead of downloading.
    force : bool, default False
        Download again, or replace a different calibration installed under the same version.
    progress : callable, optional
        Called as ``progress({"stage": "download" | "verify", "done": int, "total": int | None})``.

    Returns
    -------
    dict
        ``path`` (``<cache>/calibration/<version>/calibration.json``: pass it as ``score(calibration=...)``),
        ``reused``, ``source``, ``version``, ``url``, ``file``, ``sha256``, ``sha256_from`` (``pinned``, ``given`` or
        ``computed``), ``licence``, ``generator_version``, ``retrieved``, ``ptmlink_version``, ``cache``, ``notice``.

    Raises
    ------
    FetchError
        No pin and no ``sha256``; the download, its digest, the file or its licence failed. Nothing is cached.
    """
    info = _ptmlink.run_fetch_calibration(
        version,
        None if cache is None else _os.fspath(cache),
        sha256,
        None if from_file is None else _os.fspath(from_file),
        force,
        progress,
    )
    _warnings.warn(info["notice"], PtmlinkWarning, stacklevel=2)
    return info


@dataclass(frozen=True)
class LinksBundle:
    """A result bundle read from a folder.

    Attributes
    ----------
    links : pyarrow.Table
        ``links.parquet``.
    edges : pyarrow.Table
        ``edges.parquet`` (ptmweave network format v1).
    sites : pyarrow.Table
        ``sites.csv``: every input row with its ``status``, ``reason``, ``detail`` and number of ``links``.
    manifest : dict
        ``manifest.json``.
    path : pathlib.Path
        The folder.

    Notes
    -----
    :meth:`scores`, :meth:`unmapped`, :meth:`licences` and :meth:`context` are read-only views of the attributes above
    as ``pandas.DataFrame``. They compute and write nothing. pandas is an optional dependency
    (``pip install 'ptmlink[pandas]'``); without it they raise :class:`PtmlinkError`.
    """

    links: "pa.Table"
    edges: "pa.Table"
    sites: "pa.Table"
    manifest: dict[str, Any]
    path: _Path

    def scores(self) -> "pd.DataFrame":
        """The scores of every link.

        Returns
        -------
        pandas.DataFrame
            One row per row of ``links``, in the same order, with these columns in the order of the file:
            ``site_id``, ``enzyme_id``, ``enzyme_gene``, ``matrix``, ``kin_type``, ``log2_score``, ``percentile``,
            ``rank_percentile``, ``rank_score``, ``input_row``, and last ``probability`` only when the run applied a
            calibration. The values are those of ``links.to_pandas()``; a missing value stays missing.

        Raises
        ------
        PtmlinkError
            pandas is not installed.
        """
        _pandas("LinksBundle.scores()")
        wanted = {*_ID_COLUMNS, *_SCORE_COLUMNS}
        return self.links.select([c for c in self.links.column_names if c in wanted]).to_pandas()

    def unmapped(self) -> "pd.DataFrame":
        """The input rows that were not scored: the rows of ``sites`` with ``status == "unused"``.

        Returns
        -------
        pandas.DataFrame
            The columns of ``sites.csv``: ``input_row``, ``site_id``, ``uniprot``, ``residue``, ``position``, ``ptm``,
            ``status``, ``reason`` (a stable code), ``detail`` (the sentence) and ``links``. Empty, with the same
            columns, when every row was used. A used row that has no link (for example after ``min_percentile``) is
            not listed here: it has ``links == 0`` in ``sites``.

        Raises
        ------
        PtmlinkError
            pandas is not installed.
        """
        _pandas("LinksBundle.unmapped()")
        import pyarrow.compute as pc

        return self.sites.filter(pc.equal(self.sites["status"], "unused")).to_pandas()

    def licences(self) -> "pd.DataFrame":
        """The terms and citations that the manifest states, one per row.

        Returns
        -------
        pandas.DataFrame
            Columns ``kind``, ``name``, ``licence``, ``note``, ``flag`` (nullable boolean), ``url``, ``authors``,
            ``title``, ``journal``, ``year``, ``volume`` (both nullable integers), ``pages``, ``doi``; a cell that
            does not apply to a row is missing. ``kind`` says what the row is:

            * ``licence``: one distinct licence of the data in the outputs (``licences.licences``).
            * ``flag``: ``non_commercial`` and ``no_redistribution``, the value in ``flag``.
            * ``note``: one of ``licences.notes``.
            * ``input``: one of ``licences.inputs`` (``name``, ``licence``, ``note``).
            * ``library``: the Kinase Library (``inputs.library``: package, licence, url).
            * ``citation``: one of ``citations``.
            * ``network``, ``network_change``, ``network_licences_block``: only for a run with network context, per
              network (``name`` is ``omnipath`` or ``string``): its licence, licence url and credit (in ``note``);
              each recorded change; the ``licences`` block of a ptmweave network, as JSON text in ``note``.
            * ``calibration``, ``calibration_citation``, ``calibration_network``, ``calibration_network_change``,
              ``calibration_network_licences_block``, ``calibration_resource``, ``calibration_flag``,
              ``calibration_note``, ``calibration_warning``: only for a calibrated run, from
              ``calibration.licence``. ``calibration_resource`` has one row per licence of a curated resource
              (``licence`` missing when none was stated), its record as JSON text in ``note`` and ``licence_unknown``
              in ``flag``.

            The ``gate`` block of the manifest states no terms and adds no row.

        Raises
        ------
        PtmlinkError
            pandas is not installed.
        """
        pd = _pandas("LinksBundle.licences()")
        frame = pd.DataFrame(_licence_rows(self.manifest), columns=list(_LICENCE_COLUMNS))
        return frame.astype({"flag": "boolean", "year": "Int64", "volume": "Int64"})

    def context(self) -> "pd.DataFrame":
        """The network context columns of every link.

        This reads the columns that ``score(omnipath=..., rwr=...)`` or :func:`ptmlink.context` wrote. It is not the
        module-level function :func:`ptmlink.context`, which computes them and writes a new bundle; the two do not
        shadow each other.

        Returns
        -------
        pandas.DataFrame
            One row per row of ``links``, in the same order: ``site_id``, ``enzyme_id``, ``enzyme_gene``, ``matrix``,
            ``kin_type``, ``input_row``, ``context_omnipath``, ``context_omnipath_dc``, ``context_string``,
            ``context_string_dc``. A value is missing, never zero, where the context does not exist.

        Raises
        ------
        BundleError
            The run had no network context.
        PtmlinkError
            pandas is not installed.
        """
        if not any(c in self.links.column_names for c in _CONTEXT_COLUMNS):
            raise BundleError(
                f"{self.path}: the run had no network context: add it with `ptmlink context` "
                "(ptmlink.context in Python) or score with a network, score(omnipath=..., rwr=...)"
            )
        _pandas("LinksBundle.context()")
        wanted = {*_ID_COLUMNS, *_CONTEXT_COLUMNS}
        return self.links.select([c for c in self.links.column_names if c in wanted]).to_pandas()


def read(dir: str | _os.PathLike[str]) -> LinksBundle:  # noqa: A002 - the documented name
    """Read a result bundle written by :func:`score` or ``ptmlink score``.

    Parameters
    ----------
    dir : str or os.PathLike
        The bundle folder. It must hold ``manifest.json`` (written last, so a folder without it is an unfinished
        run), ``links.parquet``, ``edges.parquet`` and ``sites.csv``.

    Returns
    -------
    LinksBundle

    Raises
    ------
    BundleError
        A file is missing or cannot be read, or the manifest has another format. Use :func:`check` for a full
        validation.
    """
    pa = _pa()
    import pyarrow.csv as pacsv
    import pyarrow.parquet as pq

    d = _Path(dir)
    try:
        manifest = _json.loads((d / "manifest.json").read_text(encoding="utf-8"))
    except FileNotFoundError as e:
        raise BundleError(
            f"{d}: no manifest.json: not a bundle, or an unfinished run (the manifest is written last)"
        ) from e
    except (OSError, ValueError) as e:
        raise BundleError(f"{d / 'manifest.json'}: {e}") from e
    if not isinstance(manifest, dict) or manifest.get("format") != "ptmlink-links/1":
        found = manifest.get("format") if isinstance(manifest, dict) else type(manifest).__name__
        raise BundleError(f"{d}: manifest format is {found!r}, this version reads 'ptmlink-links/1'")
    text_cols = ["site_id", "uniprot", "residue", "ptm", "status", "reason", "detail"]
    try:
        links = pq.read_table(d / "links.parquet", memory_map=False)
        edges = pq.read_table(d / "edges.parquet", memory_map=False)
        sites = pacsv.read_csv(
            d / "sites.csv",
            convert_options=pacsv.ConvertOptions(
                column_types={c: pa.string() for c in text_cols},
                null_values=[""],
                strings_can_be_null=True,
            ),
        )
    except (OSError, pa.ArrowException) as e:
        raise BundleError(f"{d}: {e}") from e
    return LinksBundle(links=links, edges=edges, sites=sites, manifest=manifest, path=d)


@dataclass(frozen=True)
class Finding:
    """One problem :func:`check` found: ``severity`` (``"error"`` or ``"warning"``), a stable ``code`` and a message."""

    severity: str
    code: str
    message: str


@dataclass(frozen=True)
class CheckReport:
    """The result of :func:`check`: ``ok`` is true when no finding is an error."""

    ok: bool
    findings: tuple[Finding, ...]

    def __bool__(self) -> bool:
        return self.ok


def check(dir: str | _os.PathLike[str], calibration: str | _os.PathLike[str] | None = None) -> CheckReport:  # noqa: A002
    """Validate a result bundle (the Python form of ``ptmlink check``).

    Checks the manifest against its JSON schema, the size and sha256 of every output, the columns and types of the
    tables, and the counts and licence statements. Never raises for a malformed bundle: that is a finding.

    Parameters
    ----------
    dir : str or os.PathLike
        The bundle folder.
    calibration : str or os.PathLike, optional
        The ``calibration.json`` the bundle was scored with. The block's sha256 and the facts it copied from the file
        are then compared with the file; without it the sha256 cannot be checked.

    Returns
    -------
    CheckReport
        ``ok`` and the ``findings`` (errors and warnings, in the order found).
    """
    ok, findings = _ptmlink.run_check(_os.fspath(dir), None if calibration is None else _os.fspath(calibration))
    return CheckReport(ok=ok, findings=tuple(Finding(*f) for f in findings))


