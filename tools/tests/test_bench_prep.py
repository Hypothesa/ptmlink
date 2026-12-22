"""Tests for benchmarks/prep/make_pairs.py on INVENTED tiny inputs (made-up accessions, sequences, resource rows)."""
import csv
import importlib.util
import json
import subprocess
import sys
from pathlib import Path

PREP = Path(__file__).resolve().parents[2] / "benchmarks" / "prep"
SPEC = importlib.util.spec_from_file_location("make_pairs", PREP / "make_pairs.py")
mp = importlib.util.module_from_spec(SPEC)
sys.modules["make_pairs"] = mp
SPEC.loader.exec_module(mp)

# invented: protein Q0AAA1 has S at 3, T at 5, Y at 7 (1-based)
SEQS = {"Q0AAA1": "AASATAYAAA"}
LIC = {"SIGNOR": {"name": "CC BY 4.0"}, "KEA": {"name": "Unspecified NC-SA"}, "dbPTM": {"name": "NAR Open Access"}}


def row(enzyme="P0KIN1", sub="Q0AAA1", res="S", pos="3", mod="phosphorylation", sources="SIGNOR", refs="SIGNOR:111"):
    return {"enzyme": enzyme, "substrate": sub, "residue_type": res, "residue_offset": pos, "modification": mod,
            "sources": sources, "references": refs}


def test_classify_resource():
    c = mp.classify_resource
    assert c("SIGNOR") == "signor" and c("dbPTM") == "dbptm"
    assert c("KEA") == "sensitivity" and c("ProtMapper") == "sensitivity" and c("REACH_ProtMapper") == "sensitivity"
    assert c("phosphoELM").startswith("excluded:") and c("HPRD").startswith("excluded:")
    assert c("MIMP") == "unused:prediction" and c("HPRD_MIMP") == "unused:prediction"
    assert c("PhosphoNetworks") == "unused:high_throughput" and c("PhosphoSite") == "unused:other_resource"


def test_every_row_is_counted_by_reason():
    rows = [
        row(),                                         # usable, SIGNOR
        row(pos="5", res="T", sources="dbPTM;KEA", refs="dbPTM:222;KEA:333"),  # usable, dbPTM and KEA
        row(mod="dephosphorylation"),                  # sign -1
        row(mod="acetylation"),                        # not phospho
        row(res="K"),                                  # not S/T/Y
        row(enzyme="COMPLEX:P1_P2"),                   # enzyme not an accession
        row(sub="Q0NONE"),                             # substrate not in fasta
        row(pos="99"),                                 # beyond the sequence
        row(res="Y", pos="3"),                         # residue mismatch (position is S)
        row(sources="phosphoELM"),                     # usable row, resource excluded
    ]
    sets, sites, counts = mp.build(rows, SEQS, LIC)
    assert counts["rows_read"] == 10
    dropped = sum(v for k, v in counts.items() if k.startswith("dropped:"))
    assert dropped == 7 and counts["usable_phospho_rows"] == 3
    assert counts["dropped:dephosphorylation_sign_-1"] == 1 and counts["dropped:residue_mismatch"] == 1
    assert counts["dropped:position_beyond_sequence"] == 1 and counts["dropped:enzyme_not_accession"] == 1
    assert counts["usable_rows_without_a_used_resource"] == 1
    assert counts["resource_rows_not_used:excluded:phosphoELM:phosphoELM"] == 1
    assert [r["source_db"] for r in sets["signor"]] == ["SIGNOR"]
    assert sets["signor"][0]["licence"] == "CC BY 4.0" and sets["signor"][0]["reference"] == "PMID:111"
    assert sets["dbptm"][0]["licence"] == "" and sets["dbptm"][0]["reference"] == "PMID:222"
    assert sets["sensitivity"][0]["licence"] == "per OmniPath: Unspecified NC-SA"
    assert sites == ["Q0AAA1-S-3-phospho", "Q0AAA1-T-5-phospho"]
    assert sets["signor"][0]["target_id"] == "Q0AAA1-S-3-phospho"


def test_cli_writes_strict_columns_and_counts(tmp_path):
    enz = tmp_path / "enzsub.tsv"
    cols = ["enzyme", "substrate", "residue_type", "residue_offset", "modification", "sources", "references"]
    with open(enz, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t")
        w.writeheader()
        w.writerows([row()])
    fa = tmp_path / "p.fasta"
    fa.write_text(">sp|Q0AAA1|INV_HUMAN invented\nAASATA\nYAAA\n")
    res = tmp_path / "res.json"
    res.write_text(json.dumps(LIC))
    out = tmp_path / "out"
    subprocess.run([sys.executable, str(PREP / "make_pairs.py"), "--enzsub", str(enz), "--fasta", str(fa),
                    "--resources", str(res), "--out", str(out)], check=True, capture_output=True)
    header = (out / "pairs_signor.csv").read_text().splitlines()[0]
    assert header == "source_id,target_id,evidence_class,source_db,reference,licence"
    assert (out / "sites_union.csv").read_text().splitlines() == ["uniprot,residue,position,ptm", "Q0AAA1,S,3,phospho"]
    meta = json.loads((out / "pairs_counts.json").read_text())
    assert meta["counts"]["set:signor:pairs"] == 1 and "sha256" in meta["inputs"]["enzsub.tsv"]
