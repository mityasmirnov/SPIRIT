"""spiritqc command line: one subcommand per pipeline step."""
from __future__ import annotations

import argparse
import itertools
from pathlib import Path

import pandas as pd

from . import __version__, dna, expr, pedigree, relate, sex, simulate, verdict

SHEET_COLS = ["sample", "individual", "family", "father", "mother", "sex", "modality"]  # optional: batch, condition, ancestry


def read_sheet(path: str) -> pd.DataFrame:
    s = pd.read_csv(path, dtype=str).fillna("")
    missing = [c for c in SHEET_COLS if c not in s]
    if missing:
        raise SystemExit(f"sample sheet lacks columns: {missing}")
    s["modality"] = s.modality.str.lower()
    return s


def expected_pairs(sheet: pd.DataFrame, mod_a: str, mod_b: str) -> pd.DataFrame:
    """All pairs of files of the same individual between two modalities (within one modality: unordered pairs).
    With a `condition` column (tissue, treatment), only files of the same condition are compared: expression of one
    person differs legitimately between conditions."""
    rows = []
    keys = ["individual", "condition"] if "condition" in sheet else ["individual"]
    for _, g in sheet.groupby(keys):
        a, b = g[g.modality == mod_a]["sample"], g[g.modality == mod_b]["sample"]
        it = itertools.combinations(a, 2) if mod_a == mod_b else itertools.product(a, b)
        rows += list(it)
    return pd.DataFrame(rows, columns=["sample_a", "sample_b"])


def cmd_expr_match(a):
    sheet = read_sheet(a.samplesheet)
    ma = expr.read_matrix(a.matrix_a)
    # one modality = one matrix (the pipeline stages it twice under different names)
    mb = ma if a.matrix_b in (None, a.matrix_a) or a.modality_a == a.modality_b else expr.read_matrix(a.matrix_b)
    res = expr.match(ma, mb, expected_pairs(sheet, a.modality_a, a.modality_b), log_a=a.log_a, log_b=a.log_b,
                     pcs=a.pcs, batch=dict(zip(sheet["sample"], sheet["batch"])) if "batch" in sheet else None,
                     individual=dict(zip(sheet["sample"], sheet["individual"])), min_features=a.min_features, t_match=a.t_match, t_mismatch=a.t_mismatch)
    res.insert(2, "pair_type", f"{a.modality_a.upper()}-{a.modality_b.upper()} expression")
    res.to_csv(a.out, sep="\t", index=False)


def cmd_expr_sex(a):
    sheet = read_sheet(a.samplesheet)
    markers = sex.CHRY_PROTEIN if a.modality == "protein" else sex.CHRY
    res = sex.call(sex.score(expr.read_matrix(a.matrix), a.log, markers))
    # protein sex is analysed but less reliable than DNA or RNA sex: its discrepancies only ask for a check
    out = dna.sex_conflicts(res, sheet).assign(source=a.modality, reliability="low" if a.modality == "protein" else "high")
    out.to_csv(a.out, sep="\t", index=False)


def cmd_dna(a):
    out = dna.run(a.pairs, a.samples, read_sheet(a.samplesheet), a.ancestry, a.min_sites)
    out["pairs"].to_csv(f"{a.prefix}.dna_pairs.tsv", sep="\t", index=False)
    out["sex"].assign(source="dna").to_csv(f"{a.prefix}.dna_sex.tsv", sep="\t", index=False)
    if "ancestry" in out:
        out["ancestry"].to_csv(f"{a.prefix}.ancestry.tsv", sep="\t", index=False)


def cmd_relate(a):
    out = relate.read(a.tool, a.input)
    if a.somalier and a.tool != "somalier":
        out = relate.combine(out, relate.read("somalier", a.somalier), read_sheet(a.samplesheet))
    out.to_csv(a.out, sep="\t", index=False)


def cmd_pedigree(a):
    sheet = read_sheet(a.samplesheet)
    pairs = dna._read(a.pairs)
    sx = pd.concat([pd.read_csv(p, sep="\t") for p in a.sex]) if a.sex else None
    mixed = set(sx.loc[sx.get("excess_heterozygosity", pd.Series(False, index=sx.index)) == True, "sample"]) \
        if sx is not None else set()  # noqa: E712
    ped, rev = pedigree.review(sheet, pairs, sx, mixed)
    ped.to_csv(f"{a.prefix}.ped", sep="\t", index=False, header=False)
    rev.to_csv(f"{a.prefix}.pedigree_review.tsv", sep="\t", index=False)
    verdict.mqc(rev, "Pedigree review", "Recorded pedigree against the genetics: suggested corrections with evidence.",
                f"{a.prefix}.pedigree_review_mqc.tsv")


def read_freemix(paths: list[str]) -> dict:
    """VerifyBamID2 <sample>.selfSM files -> {sample: FREEMIX}. The sample is taken from the file name (the tool
    writes a default SEQ_ID)."""
    out = {}
    for p in paths:
        d = pd.read_csv(p, sep="\t")
        out[Path(p).name.removesuffix(".selfSM")] = float(d["FREEMIX"].iloc[0])
    return out


def cmd_verdict(a):
    sheet = read_sheet(a.samplesheet)
    pairs = pd.concat([pd.read_csv(p, sep="\t") for p in a.pairs] or [pd.DataFrame(columns=["sample_a", "sample_b", "pair_type", "call", "conflict"])])
    sx = pd.concat([pd.read_csv(p, sep="\t") for p in a.sex] or [pd.DataFrame(columns=["sample", "sex_predicted", "conflict"])])
    anc = pd.read_csv(a.ancestry, sep="\t") if a.ancestry else None
    per = verdict.samples(sheet, pairs, sx, anc, a.max_contamination, read_freemix(a.freemix))
    pairs = pairs.sort_values(["pair_type", "sample_a", "sample_b"], kind="stable")  # input order varies between runs
    pairs.to_csv(f"{a.prefix}.pairs.tsv", sep="\t", index=False)
    per.to_csv(f"{a.prefix}.samples.tsv", sep="\t", index=False)
    verdict.mqc(per, "Sample verdict", "Identity call, predicted sex and conflicts per data file.",
                f"{a.prefix}.samples_mqc.tsv")
    verdict.mqc(pairs, "Pair checks", "Every expected pair and every unexpected close pair with its call.",
                f"{a.prefix}.pairs_mqc.tsv")


def main(argv=None):
    p = argparse.ArgumentParser(prog="spiritqc", description=__doc__)
    p.add_argument("--version", action="version", version=__version__)
    sub = p.add_subparsers(dest="cmd", required=True)

    e = sub.add_parser("expr-match", help="identity from expression correlation (RNA-protein, protein-protein, ...)")
    e.add_argument("--samplesheet", required=True)
    e.add_argument("--matrix-a", required=True)
    e.add_argument("--matrix-b")
    e.add_argument("--modality-a", required=True)
    e.add_argument("--modality-b", required=True)
    e.add_argument("--log-a", action="store_true", help="log2(x+1) matrix A first (raw counts)")
    e.add_argument("--log-b", action="store_true")
    e.add_argument("--pcs", type=int, default=None, help="principal components to remove after batch centring (default: min(20, samples / 40))")
    e.add_argument("--min-features", type=int, default=200)
    e.add_argument("--t-match", type=float, default=4.0)
    e.add_argument("--t-mismatch", type=float, default=2.0)
    e.add_argument("--out", required=True)
    e.set_defaults(fn=cmd_expr_match)

    s = sub.add_parser("expr-sex", help="molecular sex from RNA or protein expression")
    s.add_argument("--samplesheet", required=True)
    s.add_argument("--matrix", required=True)
    s.add_argument("--modality", required=True)
    s.add_argument("--log", action="store_true")
    s.add_argument("--out", required=True)
    s.set_defaults(fn=cmd_expr_sex)

    d = sub.add_parser("dna", help="calls and conflicts from somalier relate / ancestry output")
    d.add_argument("--samplesheet", required=True)
    d.add_argument("--pairs", required=True)
    d.add_argument("--samples", required=True)
    d.add_argument("--ancestry")
    d.add_argument("--min-sites", type=int, default=300)
    d.add_argument("--prefix", required=True)
    d.set_defaults(fn=cmd_dna)

    v = sub.add_parser("verdict", help="combine all pair and sex tables into per-sample verdicts")
    v.add_argument("--samplesheet", required=True)
    v.add_argument("--pairs", nargs="*", default=[])
    v.add_argument("--sex", nargs="*", default=[])
    v.add_argument("--ancestry")
    v.add_argument("--freemix", nargs="*", default=[], help="VerifyBamID2 <sample>.selfSM files")
    v.add_argument("--max-contamination", type=float, default=0.03, help="DNA contamination estimate above this: check")
    v.add_argument("--prefix", required=True)
    v.set_defaults(fn=cmd_verdict)

    r = sub.add_parser("relate", help="one pair table (somalier-like columns) from any relatedness tool's output")
    r.add_argument("--tool", required=True, choices=relate.TOOLS)
    r.add_argument("--input", required=True)
    r.add_argument("--somalier", help="somalier pairs.tsv: its pairs that involve a non-DNA file (DNA-RNA, RNA-RNA) are kept")
    r.add_argument("--samplesheet", help="needed with --somalier (modality per sample)")
    r.add_argument("--out", required=True)
    r.set_defaults(fn=cmd_relate)

    g = sub.add_parser("pedigree", help="curated PED file and a review of the recorded pedigree against the genetics")
    g.add_argument("--samplesheet", required=True)
    g.add_argument("--pairs", required=True, help="somalier pairs.tsv")
    g.add_argument("--sex", nargs="*", default=[], help="sex tables (dna and expression)")
    g.add_argument("--prefix", required=True)
    g.set_defaults(fn=cmd_pedigree)

    m = sub.add_parser("simulate", help="write a synthetic study (test data)")
    m.add_argument("--outdir", required=True)
    m.add_argument("--seed", type=int, default=1)
    m.add_argument("--genotypes-at", help="also write a DNA VCF; DNA rows point to <genotypes-at>/dna.vcf.gz")
    m.set_defaults(fn=lambda a: simulate.write(a.outdir, a.seed, a.genotypes_at))

    a = p.parse_args(argv)
    a.fn(a)


if __name__ == "__main__":
    main()
