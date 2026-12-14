"""schema_kit: small drawing kit for scientific schemas (hand-built SVG, no icons).

Usage:

    from schema_kit import Svg, C, render_png
    s = Svg(1280, 600); s.title("Title", "One-sentence takeaway.")
    ...; s.write("figure.svg"); render_png("figure.svg", "figure.png")

Colours follow one semantic palette: RNA blue, splicing light blue, protein red-orange, RNA+protein purple,
DNA slate, phenotype teal, model / core indigo, neutral greys.
"""
from __future__ import annotations

import math
import subprocess
from html import escape
from pathlib import Path

INK, MUTED, FAINT, LINE = "#1f2933", "#5f6b7a", "#aab4bf", "#c9d1d9"
FONT = "Inter, 'Helvetica Neue', Arial, sans-serif"
MONO = "'JetBrains Mono', 'DejaVu Sans Mono', Menlo, monospace"


class C:  # semantic palette (one meaning per colour, used across every schema)
    RNA = "#2f6fb0"
    SPLICE = "#7fb3e0"
    PROTEIN = "#d4572a"
    SHARED = "#7b4fa0"      # RNA + protein concordant
    DNA = "#475569"
    PHENO = "#0f766e"       # HPO / phenotype / patient
    MODEL = "#3949ab"       # model, core, score
    METABOLITE = "#ca8a04"  # metabolites (gold)
    LIPID = "#be185d"       # lipids (rose)
    METHYL = "#6b8e23"      # DNA methylation (olive)
    OK = "#2e7d32"
    WARN = "#b45309"
    BG_SOFT = "#f5f7fa"


def ramp(v, vmax=1.0, lo=(238, 240, 250), hi=(40, 53, 147)):
    """Value -> colour on a light-to-dark ramp (default indigo)."""
    a = max(0.0, min(1.0, v / vmax))
    return "#%02x%02x%02x" % tuple(int(l + (h - l) * a) for l, h in zip(lo, hi))


def tint(hex_colour, a=0.12):
    """Light tint of a palette colour for panel backgrounds."""
    h = hex_colour.lstrip("#")
    r, g, b = (int(h[i:i + 2], 16) for i in (0, 2, 4))
    return "#%02x%02x%02x" % tuple(int(255 - (255 - c) * a) for c in (r, g, b))


class Svg:
    """Minimal SVG builder. Type scale: title 15, label 11, small 9.5. Every figure sits on a white card."""

    def __init__(self, w, h):
        self.w, self.h, self.p = w, h, []

    def add(self, s):
        self.p.append(s)

    def title(self, title, subtitle=None, x=30):
        self.t(x, 38, title, size=15, weight=600)
        if subtitle:
            self.t(x, 58, subtitle, fill=MUTED)

    def t(self, x, y, s, size=11, weight=400, fill=INK, anchor="start", family=FONT, italic=False):
        it = ' font-style="italic"' if italic else ""
        self.add(f'<text x="{x:.1f}" y="{y:.1f}" font-family="{family}" font-size="{size}" font-weight="{weight}" '
                 f'fill="{fill}" text-anchor="{anchor}"{it}>{escape(str(s))}</text>')

    def r(self, x, y, w, h, fill, stroke="none", sw=1, rx=2, op=1.0, dash=None):
        d = f' stroke-dasharray="{dash}"' if dash else ""
        self.add(f'<rect x="{x:.1f}" y="{y:.1f}" width="{w:.1f}" height="{h:.1f}" rx="{rx}" fill="{fill}" '
                 f'stroke="{stroke}" stroke-width="{sw}" opacity="{op}"{d}/>')

    def circle(self, x, y, rad, fill, stroke="none", sw=1, op=1.0):
        self.add(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{rad:.1f}" fill="{fill}" stroke="{stroke}" '
                 f'stroke-width="{sw}" opacity="{op}"/>')

    def line(self, x1, y1, x2, y2, c=LINE, sw=1.2, arrow=False, dash=None, op=1.0):
        m = ' marker-end="url(#ah)"' if arrow else ""
        d = f' stroke-dasharray="{dash}"' if dash else ""
        self.add(f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" stroke="{c}" stroke-width="{sw}" '
                 f'opacity="{op}"{m}{d}/>')

    def path(self, d, c=LINE, sw=1.2, arrow=False, fill="none", dash=None, op=1.0):
        m = ' marker-end="url(#ah)"' if arrow else ""
        da = f' stroke-dasharray="{dash}"' if dash else ""
        self.add(f'<path d="{d}" fill="{fill}" stroke="{c}" stroke-width="{sw}" opacity="{op}"{m}{da}/>')

    def pill(self, x, y, label, fill, ring=None, ring_w=2.2, w=None, txt=None):
        """Rounded node centred at (x, y); used for ontology terms, genes, samples."""
        w = w or max(46, 6.2 * len(label) + 16)
        self.r(x - w / 2, y - 11, w, 22, fill, ring or "#b8c0cc", ring_w if ring else 0.8, rx=11)
        self.t(x, y + 3.8, label, size=10, fill=txt or INK, anchor="middle")
        return w

    def panel(self, x, y, w, h, label=None, colour=C.MODEL, fill="#fafbfd"):
        """A framed region (e.g. 'Genotype checks') with a small coloured label."""
        self.r(x, y, w, h, fill, colour, 1.6, rx=10)
        if label:
            self.t(x + 18, y + 26, label, size=11.5, weight=600, fill=colour)

    def write(self, path):
        head = (f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {self.w} {self.h}" width="{self.w}" '
                f'height="{self.h}"><defs><marker id="ah" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="6" '
                f'markerHeight="6" orient="auto-start-reverse"><path d="M0,1 L9,5 L0,9 z" fill="{FAINT}"/></marker></defs>'
                f'<rect x="0" y="0" width="{self.w}" height="{self.h}" rx="10" fill="#ffffff"/>')
        Path(path).parent.mkdir(parents=True, exist_ok=True)
        Path(path).write_text(head + "".join(self.p) + "</svg>\n")


def logbar(s, x, y, w, v, lo, hi, colour, label):
    """Horizontal bar on a log scale with its value label (metric strips under panels)."""
    s.r(x, y, w, 8, "#eef1f4", rx=4)
    frac = (math.log10(v) - math.log10(lo)) / (math.log10(hi) - math.log10(lo))
    s.r(x, y, max(6, w * frac), 8, colour, rx=4)
    s.t(x + w + 8, y + 8, label, size=11, weight=600)


def bitrow(s, x, y, bits, on, off="#ffffff", cell=12, gap=3, stroke="#c9d1d9"):
    """A row of squares (bitsets, sample presence, feature on / off)."""
    for i, b in enumerate(bits):
        s.r(x + i * (cell + gap), y, cell, cell, on if b else off, stroke, 0.8, rx=2)


def render_png(svg_path, png_path, scale=2):
    """SVG -> PNG with headless Chromium (the Playwright headless shell in ~/.cache/ms-playwright), so the
    review sees exactly the browser render. Window = the SVG's own width / height."""
    import glob
    import re
    shells = sorted(glob.glob(str(Path.home() / ".cache/ms-playwright/chromium_headless_shell-*/*/chrome-headless-shell")))
    if not shells:
        raise RuntimeError("no chrome-headless-shell under ~/.cache/ms-playwright")
    head = Path(svg_path).read_text()[:400]
    w, h = (int(float(v)) for v in re.search(r'width="([\d.]+)" height="([\d.]+)"', head).groups())
    subprocess.run([shells[-1], "--headless", "--no-sandbox", "--disable-gpu", "--hide-scrollbars", f"--force-device-scale-factor={scale}",
                    f"--window-size={w},{h}", f"--screenshot={Path(png_path).resolve()}", f"file://{Path(svg_path).resolve()}"],
                   check=True, capture_output=True)
