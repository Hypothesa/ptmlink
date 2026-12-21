"""score() accepts paths, pandas DataFrames and pyarrow tables for the sites, and dicts, Series and tables for sequences.

Every form must give the table the path gives (the in-memory forms are written to a temporary file first).
"""

from __future__ import annotations

import pyarrow as pa
import pytest

import ptmlink

pd = pytest.importorskip("pandas")

# This module calls score() directly for reference tables; the fixture warnings are not what it tests.
pytestmark = pytest.mark.filterwarnings("ignore::ptmlink.PtmlinkWarning")


@pytest.fixture(scope="module")
def path_table(sites_csv, fasta, fake_kl, cache_dir):
    return ptmlink.score(sites_csv, fasta, fake_kl, cache=cache_dir)


def test_score_from_paths_returns_links_table(path_table):
    assert isinstance(path_table, pa.Table)
    assert path_table.num_rows == 14
    assert path_table.column("site_id").null_count < path_table.num_rows  # some sites have an id


def test_pandas_dataframe_sites_equal_the_path(run, sites_csv, path_table):
    frame = pd.read_csv(sites_csv)
    assert run(frame).equals(path_table)


def test_pyarrow_table_sites_equal_the_path(run, sites_csv, path_table):
    table = pa.Table.from_pandas(pd.read_csv(sites_csv), preserve_index=False)
    assert run(table).equals(path_table)


def test_dict_sequences_equal_the_mapping_file(run, mapping_csv, fasta, sites_csv, cache_dir, fake_kl, path_table):
    mapping = pd.read_csv(mapping_csv)
    mapping_path_table = ptmlink.score(sites_csv, mapping_csv, fake_kl, cache=cache_dir)
    seqs = dict(zip(mapping["uniprot"], mapping["sequence"].fillna("")))
    assert isinstance(seqs, dict)
    assert run(sequences=seqs).equals(mapping_path_table)


def test_series_sequences_equal_the_mapping_file(run, mapping_csv, sites_csv, cache_dir, fake_kl):
    mapping = pd.read_csv(mapping_csv)
    mapping_path_table = ptmlink.score(sites_csv, mapping_csv, fake_kl, cache=cache_dir)
    series = pd.Series(mapping["sequence"].fillna("").to_list(), index=mapping["uniprot"].to_list())
    assert run(sequences=series).equals(mapping_path_table)


def test_sequence_table_equals_the_mapping_file(run, mapping_csv, sites_csv, cache_dir, fake_kl):
    mapping_path_table = ptmlink.score(sites_csv, mapping_csv, fake_kl, cache=cache_dir)
    table = pa.Table.from_pandas(pd.read_csv(mapping_csv), preserve_index=False)
    assert run(sequences=table).equals(mapping_path_table)


def test_window_sites_need_no_sequences(run):
    frame = pd.DataFrame({"window": ["MKTAYIAKQRQISFV", "IAKQRQISFVKSHFS"]})
    table = run(frame, sequences=None)
    assert table.num_rows >= 1
    assert set(table.column("site_id").to_pylist()) <= {None}


def test_unsupported_sites_type_is_an_input_error(run):
    with pytest.raises(ptmlink.InputError, match="sites: expected a path"):
        run(42)


def test_non_string_sequence_mapping_is_an_input_error(run):
    with pytest.raises(ptmlink.InputError, match="accession strings"):
        run(sequences={"Q0SEQ1": 12})
