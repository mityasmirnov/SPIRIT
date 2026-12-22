"""spiritqc command line: one subcommand per pipeline step."""
from __future__ import annotations

import argparse
import itertools
import json
import re
from pathlib import Path

import pandas as pd

from . import __version__, dna, dnarna, dnaprot, expr, pedigree, relate, sex, simulate, verdict

SHEET_COLS = ["sample", "individual", "family", "father", "mother", "sex", "modality"]  # optional: batch, condition, ancestry


def read_sheet(path: str) -> pd.DataFrame:
    s = pd.read_csv(path, dtype=str).fillna("")
    missing = [c for c in SHEET_COLS if c not in s]
    if missing:
        raise SystemExit(f"sample sheet lacks columns: {missing}")
    s["modality"] = s.modality.str.lower()
    bad = sorted(set(s.modality) - {"dna", "array", "rna", "protein"})
    if bad:
        raise SystemExit(f"unknown modality in the sample sheet: {bad} (one of dna, array, rna, protein)")
    dup = s.loc[s["sample"].duplicated(), "sample"].unique().tolist()
    if dup:
        raise SystemExit(f"duplicated sample ids in the sample sheet: {dup[:5]}")
    return s


def expected_pairs(sheet: pd.DataFrame, mod_a: str, mod_b: str) -> pd.DataFrame:
    """All pairs of files of the same individual between two modalities (within one modality: unordered pairs).
    With a `condition` column (tissue, treatment), only files of the same condition are compared: expression of one
    person differs legitimately between conditions. An individual with files in both modalities but no condition in
    common keeps its pairs: expr.match reports them NOT_TESTABLE, so the gap is visible."""
    rows = []
    keys = ["individual", "condition"] if "condition" in sheet else ["individual"]
    for _, g in sheet.groupby(keys):
        a, b = g[g.modality == mod_a]["sample"], g[g.modality == mod_b]["sample"]
        it = itertools.combinations(a, 2) if mod_a == mod_b else itertools.product(a, b)
        rows += list(it)
    if "condition" in sheet and mod_a != mod_b:
        for _, g in sheet.groupby("individual"):
            a, b = g[g.modality == mod_a], g[g.modality == mod_b]
            if len(a) and len(b) and not set(a.condition) & set(b.condition):
                rows += list(itertools.product(a["sample"], b["sample"]))
    return pd.DataFrame(rows, columns=["sample_a", "sample_b"])


def cmd_expr_match(a):
    sheet = read_sheet(a.samplesheet)
    ma = expr.read_matrix(a.matrix_a)
    # one modality = one matrix (the pipeline stages it twice under different names)
    mb = ma if a.matrix_b in (None, a.matrix_a) or a.modality_a == a.modality_b else expr.read_matrix(a.matrix_b)
    res = expr.match(ma, mb, expected_pairs(sheet, a.modality_a, a.modality_b), log_a=a.log_a, log_b=a.log_b,
                     pcs=a.pcs, batch=dict(zip(sheet["sample"], sheet["batch"])) if "batch" in sheet else None,
                     individual=dict(zip(sheet["sample"], sheet["individual"])), min_features=a.min_features, t_match=a.t_match, t_mismatch=a.t_mismatch,
                     condition=dict(zip(sheet["sample"], sheet["condition"])) if "condition" in sheet else None)
    res.insert(2, "pair_type", f"{a.modality_a.upper()}-{a.modality_b.upper()} expression")
    res.to_csv(a.out, sep="\t", index=False)


def cmd_expr_sex(a):
    sheet = read_sheet(a.samplesheet)
    markers = sex.CHRY_PROTEIN if a.modality == "protein" else sex.CHRY
    res = sex.call(sex.score(expr.read_matrix(a.matrix), a.log, markers))
    # protein sex is analysed but less reliable than DNA or RNA sex: its discrepancies only ask for a check
    out = dna.sex_conflicts(res, sheet).assign(source=a.modality, reliability="low" if a.modality == "protein" else "high")
    # the two parts of the score, called alone, feed the karyotype screen (Y present? two X?)
    comp = sex.components(expr.read_matrix(a.matrix), a.log, markers)
    for col, name in (("y_z", "y_high"), ("xist_z", "xist_high")):
        called = sex.call(comp[col]).set_index("sample").sex_predicted.map({"male": "yes", "female": "no"}) if comp[col].notna().sum() >= 10 else pd.Series(dtype=object)
        out[name] = out["sample"].map(called).fillna("")
    out.to_csv(a.out, sep="\t", index=False)


def cmd_dna(a):
    out = dna.run(a.pairs, a.samples, read_sheet(a.samplesheet), a.ancestry, a.min_sites, a.min_call_rate)
    out["pairs"].to_csv(f"{a.prefix}.dna_pairs.tsv", sep="\t", index=False)
    out["sex"].assign(source="dna").to_csv(f"{a.prefix}.dna_sex.tsv", sep="\t", index=False)
    if "ancestry" in out:
        out["ancestry"].to_csv(f"{a.prefix}.ancestry.tsv", sep="\t", index=False)


def cmd_dnaprot_prepare(a):
    sg = pd.read_csv(a.site_gene, sep="\t", dtype={"chrom": str, "gene": str})
    sg["chrom"] = sg.chrom.str.replace("chr", "")
    keep = set(zip(sg.chrom, sg.pos))
    geno, samples, sites = dnaprot.read_vcf_dosage(a.vcf, keep)
    idx = {k: i for i, k in enumerate(sites)}
    sg["site"] = [idx.get(k, -1) for k in zip(sg.chrom, sg.pos)]
    sg = sg[sg.site >= 0][["site", "gene"]]
    gz = expr.read_matrix(a.gene_z).T                      # genes x proteomes in the file; proteomes x genes inside
    gz.columns = gz.columns.astype(str)
    pz = None
    if a.peptide_z:
        long = pd.read_csv(a.peptide_z, sep="\t", dtype={"proteome": str, "gene": str, "peptide": str})
        long["feat"] = long.gene + "|" + long.peptide
        pz = long.pivot_table(index="proteome", columns="feat", values="z")
    lof = pd.read_csv(a.lof, sep="\t", dtype={"dna": str, "gene": str}) if a.lof else None
    pers = pd.read_csv(a.persons, sep="\t", dtype=str)
    prots = pd.read_csv(a.proteomes, sep="\t", dtype={"proteome": str, "plex": str})
    dnaprot.prepare(a.out, geno=geno, samples=samples, site_gene=sg, gene_z=gz, peptide_z=pz, lof=lof, persons=pers, proteomes=prots)


def _testable_fn(P, min_proteins):
    q = P.proteomes.drop_duplicates("proteome").set_index("proteome")
    ok = q.qc_pass.astype(bool)
    if min_proteins is not None:
        ok &= q.proteins_quantified >= min_proteins
    own = P.persons.proteome.to_numpy()
    return lambda r: bool(r.A_gene_n >= dnaprot.MIN_LOCI and ok.get(own[int(r.prot)], False))


def cmd_dnaprot_cv(a):
    P = dnaprot.Prepared(a.prepared)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    S = dnaprot.cv_pairs(P)
    S.to_parquet(out / "pair_scores.parquet", index=False)
    dnaprot.route_table(S).to_csv(out / "routes_summary.csv")
    table, cut = dnaprot.heldout_three_way(S, _testable_fn(P, a.min_proteins))
    table.to_csv(out / "three_way_cv_heldout.csv", index=False)
    (out / "thresholds.json").write_text(json.dumps(cut, indent=1))


def cmd_dnaprot_fit(a):
    P = dnaprot.Prepared(a.prepared)
    spec = dnaprot.fit(P, pd.read_parquet(a.cv), a.out)
    if a.thresholds:
        th = json.loads(Path(a.thresholds).read_text())
        spec.update({"T_match": th["T_match"], "T_mismatch": th["T_mismatch"], "margin": th["margin"]})
        (Path(a.out) / "model.json").write_text(json.dumps(spec, indent=1))


def cmd_dnaprot_score(a):
    P = dnaprot.Prepared(a.prepared)
    keep = set(Path(a.dna).read_text().split()) if a.dna else None
    dna = [s for s in P.samples if keep is None or s in keep]
    O = dnaprot.score(P, a.model, dna, list(P.proteomes.proteome.drop_duplicates()))
    O.to_parquet(a.out, index=False)
    if a.annotated or a.samplesheet:
        if a.annotated:
            ann = pd.read_csv(a.annotated, sep="\t", dtype=str)
        else:  # recorded pairs: the DNA and the protein file of one individual
            sh = pd.read_csv(a.samplesheet, dtype=str)
            ann = sh[sh.modality == "dna"].merge(sh[sh.modality == "protein"], on="individual")[["sample_x", "sample_y"]]
            ann.columns = ["dna_sample", "proteome"]
        calls = dnaprot.call(O, ann, P.proteomes, a.model, a.min_proteins)
        stem = str(a.out).replace(".parquet", "")
        calls.to_csv(stem + ".calls.tsv", sep="\t", index=False)
        dnaprot.to_pairs(calls).to_csv(stem + ".pairs.tsv", sep="\t", index=False)


def _vcf_stem(path: str) -> str:
    return re.sub(r"\.(vcf|vcf\.gz|bcf)$", "", Path(str(path)).name)


def cmd_dna_rna(a):
    sheet = read_sheet(a.samplesheet)
    if a.rna_dir and "file" in sheet:
        # staged files (a pipeline task, or a local copy of files the sheet lists by URL): an RNA row takes the file of the same name in the
        # directory; the extension may differ (a BCF of the sheet is staged as VCF). A row without a file there keeps its path.
        staged = {_vcf_stem(f): str(f) for f in sorted(Path(a.rna_dir).iterdir())}
        rna = sheet.modality == "rna"
        listed = sheet.loc[rna & sheet["file"].astype(str).str.contains(r"\.(?:vcf|vcf\.gz|bcf)$", regex=True), "file"].drop_duplicates()
        same = listed[listed.map(_vcf_stem).duplicated(keep=False)]
        if len(same):   # two files of one name would take the same staged file
            raise SystemExit("dna-rna --rna-dir: RNA files of the sheet share a file name: " + ", ".join(same) + "; rename one of them")
        sheet.loc[rna, "file"] = [staged.get(_vcf_stem(f), f) if f else f for f in sheet.loc[rna, "file"]]
    dos, samples, key = dnarna.read_dna_matrix(a.dna_vcf)
    dnarna.call(sheet, dos, samples, key).to_csv(a.out, sep="\t", index=False)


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
    per = verdict.samples(sheet, pairs, sx, anc, a.max_contamination, read_freemix(a.freemix), a.protein_sex_min_males, a.protein_sex_max_male_share)
    if per.get("notes", pd.Series(dtype=str)).astype(str).ne("").any():
        print("NOTE:", per.loc[per.notes.astype(str).ne(""), "notes"].iloc[0], f"({int(per.notes.astype(str).ne('').sum())} files)")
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
    d.add_argument("--min-call-rate", type=float, default=0.8, help="ancestry is NOT_TESTABLE below this share of called ancestry sites")
    d.add_argument("--prefix", required=True)
    d.set_defaults(fn=cmd_dna)

    v = sub.add_parser("verdict", help="combine all pair and sex tables into per-sample verdicts")
    v.add_argument("--samplesheet", required=True)
    v.add_argument("--pairs", nargs="*", default=[])
    v.add_argument("--sex", nargs="*", default=[])
    v.add_argument("--ancestry")
    v.add_argument("--freemix", nargs="*", default=[], help="VerifyBamID2 <sample>.selfSM files")
    v.add_argument("--max-contamination", type=float, default=0.03, help="DNA contamination estimate above this: check")
    v.add_argument("--protein-sex-min-males", type=int, default=20, help="protein sex counts as not calibrated with at least this many recorded-male protein files ...")
    v.add_argument("--protein-sex-max-male-share", type=float, default=0.10, help="... of which fewer than this share are called male: then a recorded-male / called-female protein file raises no check")
    v.add_argument("--prefix", required=True)
    v.set_defaults(fn=cmd_verdict)

    d = sub.add_parser("dnaprot-prepare", help="DNA-protein identity: build the prepared input directory from a VCF and tables")
    d.add_argument("--vcf", required=True)
    d.add_argument("--site-gene", required=True, help="TSV chrom, pos, gene: the sites to use and the gene each lies in")
    d.add_argument("--gene-z", required=True, help="genes x proteomes matrix of protein z-scores (gene ids as in --site-gene)")
    d.add_argument("--peptide-z", help="TSV proteome, gene, peptide, z (optional)")
    d.add_argument("--lof", help="TSV dna, gene, hom: rare loss alleles (optional)")
    d.add_argument("--persons", required=True, help="TSV dna, proteome, plex: persons whose DNA and proteome are known to belong together")
    d.add_argument("--proteomes", required=True, help="TSV proteome, plex, proteins_quantified, qc_pass")
    d.add_argument("--out", required=True)
    d.set_defaults(fn=cmd_dnaprot_prepare)

    cv = sub.add_parser("dnaprot-cv", help="cross-validated pair scores, route table, held-out three-way check and cuts")
    cv.add_argument("--prepared", required=True)
    cv.add_argument("--min-proteins", type=int, help="testable proteomes need at least this many quantified proteins")
    cv.add_argument("--out", required=True)
    cv.set_defaults(fn=cmd_dnaprot_cv)

    ft = sub.add_parser("dnaprot-fit", help="fit the model on all persons")
    ft.add_argument("--prepared", required=True)
    ft.add_argument("--cv", required=True, help="pair_scores.parquet of dnaprot-cv")
    ft.add_argument("--thresholds", help="thresholds.json of dnaprot-cv (held-out cuts, with the safety rule)")
    ft.add_argument("--out", required=True)
    ft.set_defaults(fn=cmd_dnaprot_fit)

    sc = sub.add_parser("dnaprot-score", help="score every DNA against every proteome; call the recorded pairs")
    sc.add_argument("--prepared", required=True)
    sc.add_argument("--model", required=True)
    sc.add_argument("--dna", help="file with the DNA samples to score (default: all)")
    sc.add_argument("--annotated", help="TSV dna_sample, proteome: recorded pairs to call MATCH / MISMATCH / AMBIGUOUS")
    sc.add_argument("--samplesheet", help="alternative to --annotated: the recorded pairs are the dna and protein rows of one individual")
    sc.add_argument("--min-proteins", type=int)
    sc.add_argument("--out", required=True, help="parquet of all pair scores")
    sc.set_defaults(fn=cmd_dnaprot_score)

    dr = sub.add_parser("dna-rna", help="DNA-RNA identity from RNA variant calls (VCFs in the sheet's file column) against a DNA genotype matrix VCF")
    dr.add_argument("--samplesheet", required=True)
    dr.add_argument("--dna-vcf", required=True, help="multi-sample VCF of the DNA samples at the common sites (sample names = the sheet's sample ids)")
    dr.add_argument("--rna-dir", help="directory with the RNA VCFs (the staged files of a pipeline task): an RNA row takes the file there that is named "
                                      "like its `file`, whatever the extension (a .bcf row: its converted .vcf.gz); default: the paths of the sheet")
    dr.add_argument("--out", required=True)
    dr.set_defaults(fn=cmd_dna_rna)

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
    m.add_argument("--rna-calls-at", help="with --genotypes-at: also write one RNA variant-call VCF per RNA sample; RNA rows point to <rna-calls-at>/<sample>.vcf.gz")
    m.add_argument("--dnaprot", action="store_true", help="write the DNA-protein test data (prepared dir, model, samplesheet) instead")
    m.set_defaults(fn=lambda a: simulate.write_dnaprot(a.outdir, a.seed) if a.dnaprot else simulate.write(a.outdir, a.seed, a.genotypes_at, a.rna_calls_at))

    a = p.parse_args(argv)
    a.fn(a)


if __name__ == "__main__":
    main()
