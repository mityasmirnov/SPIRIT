"""SPIRIT overview schema (house style: schema_kit.py, white card; DNA slate, RNA blue, protein red-orange).

    python docs/figures/make_schemas.py <outdir of a -profile test run>   # -> docs/figures/spirit_overview.svg + .png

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


def overview(outdir):
    pairs_tsv = Path(outdir) / "somalier" / "spirit.pairs.tsv"
    s = Svg(1280, 810)
    s.title("SPIRIT: does every data file belong to the individual it is labelled with?",
            "Each file is compared with the other files of the same individual; a true pair stands out from the rest of the cohort.")
    top = 130

    # Panel 1: the modality triangle of one individual; every edge is a check, loops are within-modality checks
    s.panel(30, top - 30, 380, 440, "Checks between the files of one individual", colour=C.MODEL)
    dna, rna, prot, arr = (220, top + 95), (110, top + 265), (330, top + 265), (85, top + 95)
    s.line(dna[0] - 12, dna[1] + 24, rna[0] + 12, rna[1] - 24, c=C.DNA, sw=1.6)
    s.t(150, top + 180, "somalier", size=9.5, fill=MUTED, anchor="end")
    s.line(rna[0] + 28, rna[1], prot[0] - 28, prot[1], c=C.SHARED, sw=1.6)
    s.t(220, rna[1] + 18, "expression", size=9.5, fill=MUTED, anchor="middle")
    s.line(dna[0] + 12, dna[1] + 24, prot[0] - 12, prot[1] - 24, c=FAINT, sw=1.4, dash="4 3")
    s.t(290, top + 175, "genotype to", size=9.5, fill=FAINT)
    s.t(290, top + 188, "protein: planned", size=9.5, fill=FAINT)
    s.line(arr[0] + 22, arr[1], dna[0] - 28, dna[1], c=C.DNA, sw=1.4)
    s.t(arr[0], arr[1] + 38, "array", size=9.5, fill=MUTED, anchor="middle")
    s.t(arr[0], arr[1] + 50, "(somalier)", size=9.5, fill=MUTED, anchor="middle")

    def loop(x, y, label, dy=-1):
        y0 = y + dy * 26
        s.path(f"M {x - 12} {y0} C {x - 34} {y0 + dy * 40}, {x + 34} {y0 + dy * 40}, {x + 12} {y0}", c=INK, sw=1.3)
        s.t(x, y0 + dy * 40 + (-6 if dy < 0 else 14), label, size=9.5, fill=MUTED, anchor="middle")

    loop(*dna, "somalier: WES, WGS, repeats")
    loop(*rna, "somalier + expression", dy=1)
    loop(*prot, "replicate correlation", dy=1)
    s.circle(*arr, 20, "#ffffff", C.DNA, 1.6)
    node(s, *dna, "DNA", C.DNA)
    node(s, *rna, "RNA", C.RNA)
    node(s, *prot, "protein", C.PROTEIN)
    s.t(60, top + 392, "per file: sex (all three); ancestry (DNA, RNA); duplicates", size=9.5, fill=MUTED)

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

    # Sex, per modality, then concordance across the files of one individual
    run = Path(outdir) / "spiritqc"
    sy = top + 470
    s.t(30, sy, "Sex, per modality", size=12.5, weight=600, fill=INK)
    s.t(30, sy + 18, "light: recorded female, dark: recorded male; red ring: the planted recorded-sex error", size=9.5, fill=MUTED)
    lanes = [("DNA: X heterozygosity", "dna_sex.tsv", "x_het_ratio", C.DNA, (0, 1.2)),
             ("RNA: chrY genes minus XIST", "rna_sex.expr_sex.tsv", "sex_score", C.RNA, None),
             ("protein: chrY proteins", "protein_sex.expr_sex.tsv", "sex_score", C.PROTEIN, None)]
    for k, (lab, fname, col, colour, rng) in enumerate(lanes):
        f = next(run.glob(f"*{fname}"))
        d = pd.read_csv(f, sep="\t")
        lo, hi = rng or (d[col].min() - 0.2, d[col].max() + 0.2)
        x0, x1 = 30 + k * 410, 30 + k * 410 + 360
        y = sy + 70
        s.t(x0, y - 26, lab, size=11, weight=600, fill=colour)
        s.line(x0, y + 12, x1, y + 12, c=FAINT, sw=1)
        jit = np.random.default_rng(k)
        for _, r in d.iterrows():
            err = r["sample"].endswith("SYN23")
            fill = "#ffffff" if err else ("#b8c1cc" if r.sex_recorded == "female" else "#475569")
            v = (hi - r[col]) if k == 0 else (r[col] - lo)  # X heterozygosity is high in females: invert
            s.circle(x0 + v / (hi - lo) * (x1 - x0), y + jit.uniform(-6, 6), 4, fill,
                     BAD if err else "none", 1.6)
        s.t(x0, y + 28, "female", size=9.5, fill=MUTED)
        s.t(x1, y + 28, "male", size=9.5, fill=MUTED, anchor="end")
    s.t(30, sy + 128, "Then per individual: the predicted sex must agree across DNA, RNA and protein (and with the record).",
        size=11, fill=INK)

    # Calls
    # Calls
    y = top + 640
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
