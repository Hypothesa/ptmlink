#!/usr/bin/env python3
"""Write the licence and attribution files that go next to a calibration release asset. Standard library only.

Usage: python3 tools/make_calibration_attribution.py calibration.json [--out-dir DIR] [--force]

Reads the licence block of a `calibration.json` (written by `ptmlink calibrate`) and writes, into DIR (default: the
folder of the calibration):

- `LICENSE-calibration.txt`: the licence of the file, CC BY-NC-SA 3.0, with the canonical reference URLs (the legal code
  and the deed, which loaded when this tool was written, 2026-12-22), and the terms of the other material in it;
- `ATTRIBUTION-calibration.md`: the attribution the licence block asks for: the Kinase Library papers with their DOIs, the
  STRING credit and the changes made to it, the OmniPath licences block, and each curated resource with its licence
  (or "unknown", loudly).

These two files and `calibration-<version>.json` are the three release assets of `docs/calibration-release.md`. The
tool only reads the licence block and the generator version: it never reads a model coefficient or any score, and
it fetches nothing. It refuses a file whose licence is not CC BY-NC-SA 3.0, one without the two Kinase Library
citations, a curated resource with an unknown licence (unless --allow-unknown-licence: the owner must resolve it before
publishing, and the calibration's `licence.no_redistribution` is then true), and (without --force) an existing output
file. Exit 0 on success, 1 on a refusal.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

LICENCE = "CC BY-NC-SA 3.0"
LEGALCODE_URL = "https://creativecommons.org/licenses/by-nc-sa/3.0/legalcode"
DEED_URL = "https://creativecommons.org/licenses/by-nc-sa/3.0/"
LICENSE_NAME = "LICENSE-calibration.txt"
ATTRIBUTION_NAME = "ATTRIBUTION-calibration.md"


class Refusal(Exception):
    """The calibration cannot be turned into release files; the message says why."""


def load(path: Path) -> dict:
    try:
        doc = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError) as e:
        raise Refusal(f"{path}: cannot be read as JSON ({e})") from e
    if not isinstance(doc, dict) or not str(doc.get("format", "")).startswith("ptmlink-calibration/"):
        raise Refusal(f"{path}: not a ptmlink calibration (format {doc.get('format') if isinstance(doc, dict) else None!r})")
    lic = doc.get("licence")
    if not isinstance(lic, dict):
        raise Refusal(f"{path}: no licence block")
    if lic.get("licence") != LICENCE:
        raise Refusal(f"{path}: the licence block names {lic.get('licence')!r}, not {LICENCE!r}; refusing")
    cites = lic.get("attribution", {}).get("citations") if isinstance(lic.get("attribution"), dict) else None
    if not isinstance(cites, list) or len(cites) < 2:
        raise Refusal(f"{path}: the licence block lacks the Kinase Library citations (at least two)")
    for c in cites:
        missing = [k for k in ("authors", "title", "journal", "year", "volume", "pages", "doi") if not c.get(k)]
        if missing:
            raise Refusal(f"{path}: a citation lacks {', '.join(missing)}")
    if not isinstance(lic.get("curated_resources"), list):
        raise Refusal(f"{path}: the licence block lacks `curated_resources`")
    return doc


def citation_line(c: dict) -> str:
    return (f"{c['authors']} {c['title']} *{c['journal']}* **{c['volume']}**, {c['pages']} ({c['year']}). "
            f"doi:[{c['doi']}](https://doi.org/{c['doi']})")


def render_license(doc: dict) -> str:
    version = doc.get("generator", {}).get("version", "unknown")
    return f"""LICENSE of this calibration file (calibration-<version>.json, fitted by ptmlink {version})

This file is licensed under the Creative Commons Attribution-NonCommercial-ShareAlike 3.0 Unported licence
({LICENCE}).

  Legal code:  {LEGALCODE_URL}
  Summary:     {DEED_URL}

You may share and adapt it for NON-COMMERCIAL purposes only, you must give attribution (see
ATTRIBUTION-calibration.md, which lists the papers, the data sources and the changes), and you must distribute your
adaptations under the same licence.

It is derived from scores of the Kinase Library, which is itself {LICENCE}. It was also fitted on curated kinase-site pairs
and network data whose own terms are listed in ATTRIBUTION-calibration.md; where such a resource has a stricter
term, that term applies as well.

It is NOT covered by the BSD-3-Clause licence of the ptmlink code. It is not part of the ptmlink crate, the Python
wheels or the git repository, and must not be put into any of them. The ptmlink code (BSD-3-Clause) that reads it is
a separate work.

This file is provided without warranty of any kind.
"""


def render_attribution(doc: dict) -> str:
    lic = doc["licence"]
    gen = doc.get("generator", {})
    out: list[str] = []
    w = out.append
    w("# Attribution of the ptmlink calibration\n")
    w(f"Calibration file fitted by ptmlink {gen.get('version', 'unknown')} (created {doc.get('created', 'unknown')}), "
      f"licence **{LICENCE}**: non-commercial use, attribution, share-alike. See `{LICENSE_NAME}`.\n")
    w("## Kinase Library (CC BY-NC-SA 3.0)\n")
    w(f"{lic['attribution'].get('text', '')}\n".strip() + "\n")
    for c in lic["attribution"]["citations"]:
        w(f"- {citation_line(c)}")
    w("")
    string = lic.get("string")
    w("## STRING\n")
    if isinstance(string, dict):
        w(f"- licence: {string.get('licence') or 'not recorded'}"
          + (f" ({string['licence_url']})" if string.get("licence_url") else ""))
        if string.get("source_version"):
            w(f"- source version: {string['source_version']}")
        w(f"- credit: {string.get('credit') or 'not recorded'}")
        w(f"- changes made: {string.get('changes') or 'not recorded'}")
    else:
        w("Not used: this calibration has no STRING feature.")
    w("")
    omnipath = lic.get("omnipath")
    w("## OmniPath (through a ptmweave network)\n")
    if isinstance(omnipath, dict):
        if omnipath.get("source_version"):
            w(f"- source version: {omnipath['source_version']}")
        w("- licences block of the network, as ptmweave recorded it:\n")
        w("```json")
        w(json.dumps(omnipath.get("licences_block"), indent=2, sort_keys=True, ensure_ascii=False))
        w("```")
    else:
        w("Not used: this calibration has no OmniPath feature.")
    w("")
    w("## Curated kinase-site pairs (training labels)\n")
    resources = lic["curated_resources"]
    if not resources:
        w("No curated resource is listed.")
    for r in resources:
        licences = ", ".join(r.get("licences") or []) or "none recorded"
        flag = "  **LICENCE UNKNOWN for some or all rows: resolve before publishing**" if r.get("licence_unknown") else ""
        w(f"- `{r.get('source_db')}`: {r.get('rows')} rows; licence(s): {licences}; "
          f"rows without a licence: {r.get('rows_without_licence')}.{flag}")
    w("")
    warnings = lic.get("warnings") or []
    if warnings:
        w("## Warnings recorded when the file was fitted\n")
        for x in warnings:
            w(f"- {x}")
        w("")
    w("## Not for the BSD crate\n")
    w(lic.get("not_for_redistribution_inside_crate", "").strip() or "This file is distributed separately from ptmlink.")
    w("")
    return "\n".join(out)


def unknown_resources(doc: dict) -> list[str]:
    return [str(r.get("source_db")) for r in doc["licence"]["curated_resources"] if r.get("licence_unknown")]


def write(doc: dict, out_dir: Path, force: bool) -> list[Path]:
    targets = {out_dir / LICENSE_NAME: render_license(doc), out_dir / ATTRIBUTION_NAME: render_attribution(doc)}
    existing = [p for p in targets if p.exists()]
    if existing and not force:
        raise Refusal("already exists (use --force to replace): " + ", ".join(str(p) for p in existing))
    out_dir.mkdir(parents=True, exist_ok=True)
    for path, text in targets.items():
        path.write_text(text, encoding="utf-8", newline="\n")
    return list(targets)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Write LICENSE and ATTRIBUTION files for a calibration release asset.")
    parser.add_argument("calibration", type=Path, help="the calibration.json written by `ptmlink calibrate`")
    parser.add_argument("--out-dir", type=Path, default=None, help="default: the folder of the calibration")
    parser.add_argument("--force", action="store_true", help="replace existing output files")
    parser.add_argument("--allow-unknown-licence", action="store_true",
                        help="write the files although a curated resource has an unknown licence (for a draft, never for a release)")
    args = parser.parse_args(argv)
    try:
        doc = load(args.calibration)
        unknown = unknown_resources(doc)
        if unknown and not args.allow_unknown_licence:
            raise Refusal(
                f"the licence of these curated resources is unknown: {', '.join(unknown)}; resolve it before publishing "
                "(or pass --allow-unknown-licence for a draft)")
        written = write(doc, args.out_dir or args.calibration.resolve().parent, args.force)
    except Refusal as e:
        print(f"calibration attribution: REFUSED: {e}", file=sys.stderr)
        return 1
    for p in written:
        print(f"calibration attribution: wrote {p}")
    unknown = unknown_resources(doc)
    if unknown:
        print("calibration attribution: WARNING: the licence of these curated resources is unknown, resolve it before "
              f"publishing: {', '.join(unknown)}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
