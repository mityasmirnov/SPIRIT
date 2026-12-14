"""SPIRIT overview schema (house style: schema_kit.py, white card; DNA slate, RNA blue, protein red-orange).

    python docs/figures/make_schemas.py <somalier pairs.tsv of the test run>   # -> docs/figures/spirit_overview.svg + .png

All numbers come from the synthetic test study (tests/data/synthetic) and its pipeline test run: no real data.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from schema_kit import C, FAINT, INK, MUTED, Svg, render_png, tint

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
from spiritqc import cli, expr  # noqa: E402

OUT = Path(__file__).resolve().parent
DATA = ROOT / "tests/data/synthetic"
OKC, BAD, AMB = C.OK, "#b3261e", "#9aa5b1"


def node(s, x, y, label, col):
    s.circle(x, y, 24, col)
    s.t(x, y + 4, label, size=11, weight=600, fill="#ffffff", anchor="middle")


def edge(s, x1, y1, x2, y2, label, col, lx, ly, dash=None):
    s.line(x1, y1, x2, y2, c=col, sw=1.6, dash=dash)
    s.t(lx, ly, label, size=9.5, fill=MUTED, anchor="middle")


def expression_rows():
    sh = cli.read_sheet(DATA / "samplesheet.csv")
    a, b = expr.read_matrix(DATA / "rna_counts.tsv"), expr.read_matrix(DATA / "protein_log2.tsv")
    batch = dict(zip(sh["sample"], sh["batch"]))
    r, _ = expr.corr(expr.center_batches(expr.standardise(a, True), batch),
                     expr.center_batches(expr.standardise(b, False), batch), 200)
    return r


def overview(pairs_tsv):
    s = Svg(1280, 620)
    s.title("SPIRIT: does every data file belong to the individual it is labelled with?",
            "Each file is compared with the other files of the same individual; a true pair stands out from the rest of the cohort.")
    top = 130

    # Panel 1: one individual, its files and the checks between them
    s.panel(30, top - 30, 380, 440, "Checks between the files of one individual", colour=C.MODEL)
    px = {"dna": (130, top + 80), "dna2": (310, top + 80), "rna": (130, top + 290), "prot": (310, top + 290)}
    edge(s, *px["dna"], *px["dna2"], "DNA-DNA: same genotype", C.DNA, 220, top + 66)
    edge(s, *px["dna"], *px["rna"], "", C.DNA, 0, 0)
    s.t(118, top + 190, "DNA-RNA", size=9.5, fill=MUTED, anchor="end")
    s.t(118, top + 203, "genotype", size=9.5, fill=MUTED, anchor="end")
    edge(s, *px["dna2"], *px["prot"], "", FAINT, 0, 0, dash="4 3")
    s.t(322, top + 190, "DNA-protein", size=9.5, fill=FAINT)
    s.t(322, top + 203, "(planned)", size=9.5, fill=FAINT)
    edge(s, *px["rna"], *px["prot"], "RNA-protein: expression", C.SHARED, 220, top + 276)
    s.t(220, top + 360, "relatives: DNA relatedness", size=9.5, fill=MUTED, anchor="middle")
    s.t(220, top + 374, "against the recorded pedigree", size=9.5, fill=MUTED, anchor="middle")
    node(s, *px["dna"], "DNA", C.DNA)
    node(s, *px["dna2"], "array", C.DNA)
    node(s, *px["rna"], "RNA", C.RNA)
    node(s, *px["prot"], "protein", C.PROTEIN)
    s.t(60, top + 20, "also per file: sex, ancestry, contamination", size=9.5, fill=MUTED)

    # Panel 2: expression matching, worked example
    r = expression_rows()
    s.panel(440, top - 30, 400, 440, "RNA-protein: correlation with every proteome", colour=C.SHARED)
    x0, x1 = 470, 810
    lo, hi = -0.15, 0.5
    sx = lambda v: x0 + (v - lo) / (hi - lo) * (x1 - x0)  # noqa: E731
    for row, (sample, label, y) in enumerate([("RNA_SYN05", "clean sample", top + 110), ("RNA_SYN20", "swapped sample", top + 270)]):
        vals = r.loc[sample]
        exp, best = "PROT_" + sample[4:], vals.idxmax()
        s.t(x0, y - 50, label, size=11, weight=600, fill=INK)
        s.line(x0, y + 16, x1, y + 16, c=FAINT, sw=1)
        for t in (0.0, 0.2, 0.4):
            s.line(sx(t), y + 16, sx(t), y + 20, c=FAINT, sw=1)
            s.t(sx(t), y + 32, f"{t:.1f}", size=9.5, fill=MUTED, anchor="middle")
        rng = np.random.default_rng(row)
        for c, v in vals.items():
            if c not in (exp, best):
                s.circle(sx(v), y + rng.uniform(-8, 8), 3.2, "#c9d1d9")
        ok = best == exp
        s.circle(sx(vals[exp]), y, 6, OKC if ok else BAD)
        s.t(sx(vals[exp]), y - 14, f"recorded partner r = {abs(vals[exp]) if abs(vals[exp]) < 0.005 else vals[exp]:.2f}", size=9.5, fill=OKC if ok else BAD,
            anchor="end" if ok else "middle")
        if not ok:
            s.circle(sx(vals[best]), y, 6, "#ffffff", C.SHARED, 2)
            s.t(sx(vals[best]), y - 14, f"best: another individual, {vals[best]:.2f}", size=9.5, fill=C.SHARED, anchor="end")
        s.t(x1, y + 48, "MATCH" if ok else "MISMATCH: swap reported", size=11, weight=600, fill=OKC if ok else BAD, anchor="end")
    s.t(x0, top + 395, "x: Pearson r over 1,999 genes (batch-centred); grey: other proteomes", size=9.5, fill=MUTED)

    # Panel 3: genotype relatedness, all DNA pairs of the test study
    p = pd.read_csv(pairs_tsv, sep="\t")
    s.panel(870, top - 30, 380, 440, "DNA-DNA: relatedness of every pair", colour=C.DNA)
    bx0, bx1, base = 900, 1220, top + 300
    bins = np.linspace(-0.1, 1.05, 24)
    h, edges = np.histogram(p.relatedness, bins=bins)
    hl = np.log10(h + 1)
    w = (bx1 - bx0) / len(h)
    for i, v in enumerate(hl):
        mid = (edges[i] + edges[i + 1]) / 2
        col = BAD if mid >= 0.8 else C.DNA if mid >= 0.35 else FAINT
        s.r(bx0 + i * w + 1, base - v * 80, w - 2, v * 80, col)
    sx3 = lambda v: bx0 + (v + 0.1) / 1.15 * (bx1 - bx0)  # noqa: E731
    for t, lab in ((0.35, "first-degree"), (0.8, "same")):
        s.line(sx3(t), base - 220, sx3(t), base, c=MUTED, sw=1, dash="4 3")
        s.t(sx3(t) + 4, base - 210, lab, size=9.5, fill=MUTED)
    for t in (0, 0.5, 1.0):
        s.t(sx3(t), base + 16, f"{t:g}", size=9.5, fill=MUTED, anchor="middle")
    n_unrel, n_first, n_same = int((p.relatedness < 0.35).sum()), int(((p.relatedness >= 0.35) & (p.relatedness < 0.8)).sum()), int((p.relatedness >= 0.8).sum())
    s.t(sx3(0), base - hl.max() * 80 - 10, f"{n_unrel} unrelated", size=9.5, fill=MUTED, anchor="middle")
    s.t(sx3(0.5), base - hl.max() * 80 - 10, f"{n_first} first-degree", size=9.5, fill=C.DNA, anchor="middle")
    s.t(sx3(1.0) - 10, base - hl.max() * 80 - 10, f"{n_same} mix-up", size=9.5, fill=BAD, anchor="middle")
    s.t(bx0, top + 360, "x: somalier relatedness; bar height: log number of pairs", size=9.5, fill=MUTED)
    s.t(bx0, top + 378, "recorded parents checked against the pedigree", size=9.5, fill=MUTED)

    # Calls
    y = top + 450
    for i, (lab, col) in enumerate((("MATCH", OKC), ("AMBIGUOUS", AMB), ("MISMATCH", BAD), ("NOT TESTABLE", "#c9d1d9"))):
        s.r(30 + i * 170, y, 14, 14, col, rx=3)
        s.t(52 + i * 170, y + 11, lab, size=11, fill=INK)
    s.t(720, y + 11, "Synthetic test study: 24 individuals, 76 files, 4 planted errors; all found, no clean file flagged.",
        size=9.5, fill=MUTED)
    svg = OUT / "spirit_overview.svg"
    s.write(svg)
    render_png(svg, OUT / "spirit_overview.png")


if __name__ == "__main__":
    overview(sys.argv[1])
