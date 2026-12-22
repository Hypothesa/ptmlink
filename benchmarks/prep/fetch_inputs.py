#!/usr/bin/env python3
"""Download the public inputs of the v0.2 benchmark (task 10.2) into one folder, outside the repository.

Python tooling only: it is NOT product code (CLAUDE.md rule 6 covers src/). Nothing it downloads is ever committed.
It prints, for every file, the URL, the date read, the size and the sha256.

URLs, checked with a HEAD request or a first read on 2026-12-22:

* UniProt reviewed human proteome, FASTA (canonical sequences only) and the accession list:
  https://rest.uniprot.org/uniprotkb/stream?query=reviewed:true+AND+organism_id:9606&format=fasta  (and format=list)
  (HTTP 200, text/plain;format=fasta, X-API-Deployment-Date 15-December-2026). UniProt is CC BY 4.0.
* STRING v12.0 human links and aliases (CC BY 4.0):
  https://stringdb-downloads.org/download/protein.links.v12.0/9606.protein.links.v12.0.txt.gz  (83,164,437 bytes)
  https://stringdb-downloads.org/download/protein.aliases.v12.0/9606.protein.aliases.v12.0.txt.gz  (19,777,800 bytes)
* OmniPath web service (https://omnipathdb.org/, server version read from /about). Every resource keeps its own licence;
  the table of licences is /resources?format=json.
  /enzsub?organisms=9606&genesymbols=yes&fields=sources,references,curation_effort
  /interactions?datasets=omnipath&organisms=9606&genesymbols=yes&fields=sources,references,curation_effort,type
  (the parameters ptmweave's connector sends, docs/sources/omnipath.md of ptmweave, read 2026-12-22).

Usage: fetch_inputs.py OUTDIR [--only NAME ...]
"""
import argparse
import datetime
import hashlib
import sys
import urllib.request
from pathlib import Path

UA = "ptmlink-benchmark-prep/0.2 (research benchmark; no personal data)"

FILES = {
    "human_reviewed.fasta": "https://rest.uniprot.org/uniprotkb/stream?query=reviewed:true+AND+organism_id:9606&format=fasta",
    "human_reviewed.list": "https://rest.uniprot.org/uniprotkb/stream?query=reviewed:true+AND+organism_id:9606&format=list",
    "9606.protein.links.v12.0.txt.gz": "https://stringdb-downloads.org/download/protein.links.v12.0/9606.protein.links.v12.0.txt.gz",
    "9606.protein.aliases.v12.0.txt.gz": "https://stringdb-downloads.org/download/protein.aliases.v12.0/9606.protein.aliases.v12.0.txt.gz",
    "omnipath_about.txt": "https://omnipathdb.org/about",
    "omnipath_resources.json": "https://omnipathdb.org/resources?format=json",
    "omnipath_enzsub.tsv": "https://omnipathdb.org/enzsub?organisms=9606&genesymbols=yes&fields=sources,references,curation_effort",
    "omnipath_interactions.tsv": "https://omnipathdb.org/interactions?datasets=omnipath&organisms=9606&genesymbols=yes&fields=sources,references,curation_effort,type",
}


def sha256_of(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def download(url: str, dest: Path) -> None:
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    tmp = dest.with_suffix(dest.suffix + ".part")
    with urllib.request.urlopen(req, timeout=600) as r, open(tmp, "wb") as out:
        while True:
            b = r.read(1 << 20)
            if not b:
                break
            out.write(b)
    tmp.replace(dest)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("outdir", type=Path)
    ap.add_argument("--only", nargs="*", help="file names to fetch (default: all)")
    a = ap.parse_args()
    a.outdir.mkdir(parents=True, exist_ok=True)
    names = a.only or list(FILES)
    unknown = [n for n in names if n not in FILES]
    if unknown:
        print(f"unknown name(s) {unknown}; known: {list(FILES)}", file=sys.stderr)
        return 2
    for n in names:
        dest = a.outdir / n
        if not dest.exists():
            download(FILES[n], dest)
        when = datetime.date.today().isoformat()
        print(f"{n}\n  url    {FILES[n]}\n  read   {when}\n  bytes  {dest.stat().st_size}\n  sha256 {sha256_of(dest)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
