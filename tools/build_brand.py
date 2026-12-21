#!/usr/bin/env python3
"""Generate the ptmlink marks in docs/assets/brand/. Needs only the standard library.

The frame is the one shared by the PhosKinTime projects: a navy rounded square with two copper angle brackets (as in
ptmweave and ptmcurve). The glyph is this repository's subject: one enzyme (lavender hub) linked to three PTM sites
(amber, one in red). The accent is violet, a colour the sibling marks do not use. The letters are monoline strokes
drawn here (no font outlines); the subtitle is SVG text in the viewer's sans-serif font. All shapes are original work
of this project.

Usage:
    python3 tools/build_brand.py [--out DIR] [--no-rasters]
Rasters (PNG, ICO) are made from the SVGs with Inkscape when it is on PATH."""
import argparse
import shutil
import struct
import subprocess
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "docs" / "assets" / "brand"
NAVY, NAVY_DARK, COPPER = "#1f2a44", "#141c30", "#c4692f"
VIOLET, LAVENDER = "#9d7fe0", "#c9b6f5"
AMBER, RED = "#ffbf69", "#e71d36"
NAME = "ptmlink"
SUBTITLE = "Enzyme-to-site links for PTM sites, from public data"
FONT = "'Segoe UI', 'Helvetica Neue', Helvetica, Arial, sans-serif"
# One enzyme hub on the left, three sites on the right; the middle site (red) is the strongest link.
HUB = (150, 256)
SITES = ((362, 184), (362, 256), (362, 328))


def brackets(left, right, top, bottom, depth, width):
    """The two copper angle brackets of the shared frame."""
    mid = (top + bottom) / 2
    d = f"M{left + depth} {top}L{left} {mid:g}L{left + depth} {bottom}M{right - depth} {top}L{right} {mid:g}L{right - depth} {bottom}"
    return f'<path d="{d}" fill="none" stroke="{COPPER}" stroke-width="{width}" stroke-linecap="round" stroke-linejoin="round"/>'


def links(width):
    """Three curves from the hub to the sites, each leaving the hub and entering its site horizontally."""
    hx, hy = HUB[0] + 46, HUB[1]  # the hub's right edge
    return "".join(
        f'<path d="M{hx} {hy}C{hx + 60} {hy} {sx - 60} {sy} {sx - 24} {sy}" fill="none" stroke="{VIOLET}" '
        f'stroke-width="{width}" stroke-linecap="round"/>'
        for sx, sy in SITES
    )


def mark():
    """The full mark on a 512 x 512 canvas."""
    dots = "".join(
        f'<circle cx="{x}" cy="{y}" r="24" fill="{RED if i == 1 else AMBER}" stroke="{NAVY}" stroke-width="8"/>'
        for i, (x, y) in enumerate(SITES)
    )
    hub = f'<circle cx="{HUB[0]}" cy="{HUB[1]}" r="46" fill="{LAVENDER}" stroke="{NAVY}" stroke-width="10"/>'
    return (f'<rect width="512" height="512" rx="104" fill="{NAVY}"/>{brackets(38, 474, 168, 344, 30, 18)}'
            f'{links(16)}{hub}{dots}')


def favicon():
    """Simplified for 16 px: frame, hub, three links, one red site."""
    hub = f'<circle cx="17" cy="32" r="7" fill="{LAVENDER}" stroke="{NAVY}" stroke-width="1.5"/>'
    site_xy = ((50, 18), (50, 32), (50, 46))
    link = "".join(
        f'<path d="M23 32C31 32 37 {y} 45 {y}" fill="none" stroke="{VIOLET}" stroke-width="3.5" stroke-linecap="round"/>'
        for _, y in site_xy
    )
    dots = "".join(
        f'<circle cx="{x}" cy="{y}" r="4.5" fill="{RED if i == 1 else AMBER}" stroke="{NAVY}" stroke-width="1.2"/>'
        for i, (x, y) in enumerate(site_xy)
    )
    return f'<rect width="64" height="64" rx="14" fill="{NAVY}"/>{brackets(5, 59, 21, 43, 4, 3.5)}{link}{hub}{dots}'


# Monoline glyphs, x-height from y = 58 to the baseline y = 112: (path at pen position x, advance width).
GLYPHS = {
    "p": (lambda x: f"M{x + 6} 58V136M{x + 6} 85a22 27 0 1 1 44 0a22 27 0 1 1 -44 0", 60),
    "t": (lambda x: f"M{x + 14} 40V100q0 12 12 12h8M{x + 2} 60H{x + 32}", 40),
    "m": (lambda x: f"M{x + 6} 58V112M{x + 6} 78q0 -20 18 -20q18 0 18 20V112M{x + 42} 78q0 -20 18 -20q18 0 18 20V112", 86),
    "l": (lambda x: f"M{x + 8} 40V112", 24),
    "i": (lambda x: f"M{x + 8} 58V112M{x + 8} 40V42", 24),
    "n": (lambda x: f"M{x + 6} 58V112M{x + 6} 78q0 -20 18 -20q18 0 18 20V112", 46),
    "k": (lambda x: f"M{x + 6} 40V112M{x + 6} 90L{x + 34} 58M{x + 16} 74L{x + 38} 112", 44),
}


def letters(text, x, color, width=15):
    """``text`` as stroked glyphs starting at ``x``; returns (svg, advance width)."""
    parts, pen = [], x
    for ch in text:
        draw, advance = GLYPHS[ch]
        parts.append(draw(pen))
        pen += advance
    return (f'<path d="{"".join(parts)}" fill="none" stroke="{color}" stroke-width="{width}" stroke-linecap="round" '
            f'stroke-linejoin="round"/>'), pen - x


def svg(w, h, body, label):
    return f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" role="img" aria-label="{label}">{body}</svg>\n'


def lettering(x, ink, accent, sub):
    """Name and subtitle; returns (svg, right edge)."""
    a, wa = letters("ptm", x, ink)
    b, wb = letters("link", x + wa + 6, accent)
    text = f'<text x="{x + 2}" y="182" font-family="{FONT}" font-size="30" font-weight="600" fill="{sub}">{SUBTITLE}</text>'
    return a + b + text, x + wa + 6 + wb


def wordmark(ink, accent, sub):
    body, right = lettering(196, ink, accent, sub)
    return svg(max(round(right + 12), 196 + 900), 192, f'<g transform="translate(0 6) scale({168 / 512})">{mark()}</g>{body}', f"{NAME}: {SUBTITLE}")


def social():
    """The 1280 x 640 GitHub card: mark above the lettering."""
    body, right = lettering(0, "#f4f6fb", LAVENDER, "#e8935c")
    return svg(1280, 640, f'<rect width="1280" height="640" fill="{NAVY_DARK}"/><g transform="translate(500 70) scale({280 / 512})">{mark()}</g>'
               f'<g transform="translate({(1280 - right) / 2:.1f} 370)">{body}</g>', f"{NAME}: {SUBTITLE}")


def svgs():
    return {"logo.svg": svg(512, 512, mark(), NAME).replace("<svg ", '<svg width="512" height="512" ', 1),
            "favicon.svg": svg(64, 64, favicon(), NAME).replace("<svg ", '<svg width="64" height="64" ', 1),
            "wordmark-light.svg": wordmark(NAVY, "#5b3f8c", "#a3531f"),
            "wordmark-dark.svg": wordmark("#f4f6fb", LAVENDER, "#e8935c")}


def rasters(out):
    inkscape = shutil.which("inkscape")
    if not inkscape:
        print("inkscape not found: logo-512.png, apple-touch-icon.png, favicon.ico, social-preview.png not written")
        return
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        (tmp / "social.svg").write_text(social())

        def png(src, dst, w, h):
            subprocess.run([inkscape, str(src), "-w", str(w), "-h", str(h), "-o", str(dst)], check=True, capture_output=True)
        png(out / "logo.svg", out / "logo-512.png", 512, 512)
        png(out / "logo.svg", out / "apple-touch-icon.png", 180, 180)
        png(tmp / "social.svg", out / "social-preview.png", 1280, 640)
        sizes = (16, 32, 48)
        for s in sizes:
            png(out / "favicon.svg", tmp / f"{s}.png", s, s)
        data = [(tmp / f"{s}.png").read_bytes() for s in sizes]
    # ICO container with PNG entries
    head, offset = bytearray(struct.pack("<HHH", 0, 1, len(sizes))), 6 + 16 * len(sizes)
    for s, d in zip(sizes, data):
        head += struct.pack("<BBBBHHII", s, s, 0, 0, 1, 32, len(d), offset)
        offset += len(d)
    (out / "favicon.ico").write_bytes(bytes(head) + b"".join(data))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", type=Path, default=OUT, help=f"output directory (default: {OUT.relative_to(ROOT)})")
    ap.add_argument("--no-rasters", action="store_true", help="write only the SVGs")
    args = ap.parse_args(argv)
    out = args.out
    out.mkdir(parents=True, exist_ok=True)
    for name, text in svgs().items():
        (out / name).write_text(text)
    if not args.no_rasters:
        rasters(out)
    print("wrote", ", ".join(sorted(p.name for p in out.iterdir())))


if __name__ == "__main__":
    main()
