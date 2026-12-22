"""DNA-RNA identity from RNA variant calls: own DNA matches, a swapped RNA is a MISMATCH, sparse RNA is not testable."""
import gzip

import numpy as np
import pandas as pd

from spiritqc import dnarna


def _study(tmp_path, n_people=6, n_sites=3000, seed=1):
    rng = np.random.default_rng(seed)
    g = rng.binomial(2, rng.uniform(0.2, 0.5, n_sites), (n_people, n_sites))
    sites = [("1", 1000 + 10 * i, "A", "C") for i in range(n_sites)]
    names = [f"D{i}" for i in range(n_people)]
    gt = {0: "0/0", 1: "0/1", 2: "1/1"}
    with gzip.open(tmp_path / "dna.vcf.gz", "wt") as f:
        f.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(names) + "\n")
        for j, (c, p, r, a) in enumerate(sites):
            f.write(f"{c}\t{p}\t.\t{r}\t{a}\t.\tPASS\t.\tGT\t" + "\t".join(gt[x] for x in g[:, j]) + "\n")
    rows = []
    for i in range(n_people):  # RNA of person i: alt calls where the person carries an allele (80 % of those, expression)
        carry = np.flatnonzero(g[i] > 0)
        keep = rng.random(len(carry)) < 0.8
        with gzip.open(tmp_path / f"r{i}.vcf.gz", "wt") as f:
            f.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tR\n")
            for j in carry[keep]:
                f.write(f"1\t{sites[j][1]}\t.\tA\tC\t.\tPASS\t.\tGT\t0/1\n")
        rows += [(f"D{i}", f"I{i}", "dna", ""), (f"R{i}", f"I{i}", "rna", str(tmp_path / f"r{i}.vcf.gz"))]
    return pd.DataFrame(rows, columns=["sample", "individual", "modality", "file"])


def test_match_mismatch_and_not_testable(tmp_path):
    sheet = _study(tmp_path)
    sheet.loc[sheet["sample"] == "R3", "individual"] = "I4"   # R3 recorded as person 4, but it is person 3's RNA
    sheet.loc[sheet["sample"] == "R4", "individual"] = "I3"
    dos, samples, key = dnarna.read_dna_matrix(str(tmp_path / "dna.vcf.gz"))
    out = dnarna.call(sheet, dos, samples, key).set_index(["sample_a", "sample_b"])
    assert out.at[("D0", "R0"), "call"] == "MATCH" and out.at[("D1", "R1"), "call"] == "MATCH"
    assert out.at[("D4", "R3"), "call"] == "MISMATCH" and out.at[("D3", "R4"), "call"] == "MISMATCH"   # swapped labels
    open(tmp_path / "r5.vcf.gz", "wb").close()
    with gzip.open(tmp_path / "r5.vcf.gz", "wt") as f:
        f.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tR\n1\t1000\t.\tA\tC\t.\tPASS\t.\tGT\t0/1\n")
    assert dnarna.call(sheet, dos, samples, key).set_index(["sample_a", "sample_b"]).at[("D5", "R5"), "call"] == "NOT_TESTABLE"


def _sheet_csv(tmp_path, sheet):
    for c in ("family", "father", "mother", "sex"):
        sheet[c] = ""
    sheet.to_csv(tmp_path / "samplesheet.csv", index=False)
    return str(tmp_path / "samplesheet.csv")


def test_cli_reads_the_paths_of_the_sheet(tmp_path):
    from spiritqc import cli
    sheet = _study(tmp_path)
    sheet.loc[sheet["sample"] == "R3", "individual"] = "I4"
    sheet.loc[sheet["sample"] == "R4", "individual"] = "I3"
    sheet.loc[len(sheet)] = ["R0b", "I0", "rna", "r0.bam"]   # an RNA alignment is not a variant call: no row, no crash
    cli.main(["dna-rna", "--samplesheet", _sheet_csv(tmp_path, sheet), "--dna-vcf", str(tmp_path / "dna.vcf.gz"), "--out", str(tmp_path / "o.tsv")])
    out = pd.read_csv(tmp_path / "o.tsv", sep="\t").set_index("sample_b")
    assert set(out.index) == {f"R{i}" for i in range(6)} and (out.pair_type == "DNA-RNA genotype").all()
    assert set(out.index[out.call == "MISMATCH"]) == {"R3", "R4"} and (out.call.drop(["R3", "R4"]) == "MATCH").all()


def test_cli_takes_staged_files_by_name(tmp_path):
    """In a pipeline task the sheet still holds the original paths or URLs; the files lie in one directory under their names."""
    import pytest
    from spiritqc import cli
    sheet = _study(tmp_path)
    direct = dnarna.call(sheet, *dnarna.read_dna_matrix(str(tmp_path / "dna.vcf.gz")))
    sheet["file"] = sheet["file"].map(lambda f: f and "https://example.org/calls/" + f.rsplit("/", 1)[1])
    sheet.loc[sheet["sample"] == "R1", "file"] = "https://example.org/calls/r1.bcf"   # a BCF of the sheet is staged as VCF
    s = _sheet_csv(tmp_path, sheet)
    args = ["dna-rna", "--samplesheet", s, "--dna-vcf", str(tmp_path / "dna.vcf.gz"), "--out", str(tmp_path / "o.tsv")]
    cli.main(args + ["--rna-dir", str(tmp_path)])
    pd.testing.assert_frame_equal(pd.read_csv(tmp_path / "o.tsv", sep="\t"), direct.astype({"score": float}), check_dtype=False)
    (tmp_path / "empty").mkdir()
    with pytest.raises(FileNotFoundError):    # nothing staged: the path of the sheet is tried, not skipped
        cli.main(args + ["--rna-dir", str(tmp_path / "empty")])
    (tmp_path / "r1.bcf").write_bytes(b"BCF\x02\x02")
    sheet["file"] = sheet["file"].str.replace("https://example.org/calls", str(tmp_path))
    with pytest.raises(SystemExit, match="BCF is not read"):
        cli.main(["dna-rna", "--samplesheet", _sheet_csv(tmp_path, sheet), "--dna-vcf", str(tmp_path / "dna.vcf.gz"), "--out", str(tmp_path / "o.tsv")])


def test_synthetic_rna_calls_planted_swap(tmp_path):
    """The RNA variant calls of the synthetic study: the planted RNA swap is the only MISMATCH, and its DNA and RNA files fail."""
    from spiritqc import cli
    d = str(tmp_path)
    cli.main(["simulate", "--outdir", d, "--genotypes-at", "https://example.org/dna", "--rna-calls-at", "https://example.org/rna"])
    s = str(tmp_path / "samplesheet.csv")
    cli.main(["dna-rna", "--samplesheet", s, "--dna-vcf", str(tmp_path / "dna.vcf"), "--rna-dir", d, "--out", str(tmp_path / "dr.tsv")])
    out = pd.read_csv(tmp_path / "dr.tsv", sep="\t").set_index("sample_b")
    assert len(out) == 24 and set(out.index[out.call == "MISMATCH"]) == {"RNA_SYN20", "RNA_SYN21"}
    assert (out.call.drop(["RNA_SYN20", "RNA_SYN21"]) == "MATCH").all()
    cli.main(["verdict", "--samplesheet", s, "--pairs", str(tmp_path / "dr.tsv"), "--prefix", str(tmp_path / "spirit")])
    v = pd.read_csv(tmp_path / "spirit.samples.tsv", sep="\t").set_index("sample")
    assert set(v.index[v.status == "fail"]) == {"DNA_SYN20", "DNA_SYN21", "RNA_SYN20", "RNA_SYN21"}
    assert (v.status[(v.modality != "protein") & (v.status != "fail")] == "pass").all()


def test_dna_without_reference_genotypes_is_not_testable(tmp_path):
    """Variant-only DNA VCFs (merged without reference calls) hold './.' where a sample has no alternative allele: every DNA would score 1.0."""
    sheet = _study(tmp_path)
    full = gzip.open(tmp_path / "dna.vcf.gz", "rt").read()
    with gzip.open(tmp_path / "sparse.vcf.gz", "wt") as f:
        f.write(full.replace("0/0", "./."))
    swapped = sheet.copy()
    rna = swapped.modality == "rna"
    swapped.loc[rna, "individual"] = np.roll(swapped.loc[rna, "individual"].to_numpy(), 1)   # every RNA recorded for another person
    out = dnarna.call(swapped, *dnarna.read_dna_matrix(str(tmp_path / "sparse.vcf.gz")))
    assert len(out) == 6 and (out.call == "NOT_TESTABLE").all() and out.score.isna().all()
    assert (dnarna.call(swapped, *dnarna.read_dna_matrix(str(tmp_path / "dna.vcf.gz"))).call == "MISMATCH").all()   # same labels, full genotypes
    # one DNA sample without reference genotypes among full ones: its own row is not testable and it is no "other person" evidence
    lines = [t.split("\t") for t in full.rstrip("\n").split("\n")]
    with gzip.open(tmp_path / "mixed.vcf.gz", "wt") as f:
        f.write("\n".join("\t".join(t[:12] + [t[12].replace("0/0", "./.")] + t[13:]) if len(t) > 12 else "\t".join(t) for t in lines) + "\n")
    sheet.loc[sheet["sample"] == "R3", "individual"] = "I4"   # person 3's RNA recorded for person 4; D3 has no reference genotypes
    out = dnarna.call(sheet, *dnarna.read_dna_matrix(str(tmp_path / "mixed.vcf.gz"))).set_index(["sample_a", "sample_b"])
    assert out.at[("D4", "R3"), "call"] == "AMBIGUOUS" and out.at[("D0", "R0"), "call"] == "MATCH"


def _joint_rna(tmp_path, names):
    """One multi-sample RNA VCF from the per-sample files r0 .. r5 of _study, the columns in the given order."""
    pos = {n: {line.split("\t")[1] for line in gzip.open(tmp_path / f"r{n[1:]}.vcf.gz", "rt") if not line.startswith("#")} for n in names}
    with gzip.open(tmp_path / "joint.vcf.gz", "wt") as f:
        f.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(names) + "\n")
        for p in sorted(set().union(*pos.values()), key=int):
            f.write(f"1\t{p}\t.\tA\tC\t.\tPASS\t.\tGT\t" + "\t".join("0/1" if p in pos[n] else "./." for n in names) + "\n")
    return str(tmp_path / "joint.vcf.gz")


def test_multi_sample_rna_vcf_is_read_by_sample_name(tmp_path):
    import pytest
    sheet = _study(tmp_path)
    rna = sheet.modality == "rna"
    sheet.loc[rna, "file"] = _joint_rna(tmp_path, [f"R{i}" for i in reversed(range(6))])   # every RNA row lists the same file
    dos, samples, key = dnarna.read_dna_matrix(str(tmp_path / "dna.vcf.gz"))
    out = dnarna.call(sheet, dos, samples, key)
    assert len(out) == 6 and (out.call == "MATCH").all()
    _joint_rna(tmp_path, ["R0", "R1"])
    sheet.loc[sheet["sample"] == "R1", "sample"] = "Rx"       # several samples in the file, none named like the row: refused, not guessed
    with pytest.raises(SystemExit, match="Rx"):
        dnarna.call(sheet[sheet.individual.isin(["I0", "I1"])], dos, samples, key)


def test_no_dna_in_the_matrix_gives_a_header_only_table_that_verdict_reads(tmp_path, capsys):
    from spiritqc import cli
    sheet = _study(tmp_path)
    sheet.loc[sheet.modality == "dna", "sample"] = [f"X{i}" for i in range(6)]   # the names of the matrix are not the sheet's sample ids
    s = _sheet_csv(tmp_path, sheet)
    cli.main(["dna-rna", "--samplesheet", s, "--dna-vcf", str(tmp_path / "dna.vcf.gz"), "--out", str(tmp_path / "o.tsv")])
    assert "R0" in capsys.readouterr().err
    out = pd.read_csv(tmp_path / "o.tsv", sep="\t")
    assert len(out) == 0 and {"sample_a", "sample_b", "pair_type", "call", "conflict"} <= set(out.columns)
    cli.main(["verdict", "--samplesheet", s, "--pairs", str(tmp_path / "o.tsv"), "--prefix", str(tmp_path / "spirit")])
    assert len(pd.read_csv(tmp_path / "spirit.samples.tsv", sep="\t")) == len(sheet)


def test_rna_dir_refuses_two_rows_with_one_file_name(tmp_path):
    import pytest
    from spiritqc import cli
    sheet = _study(tmp_path)
    sheet.loc[len(sheet)] = ["R0b", "I0", "rna", "/a/aligned.bam"]   # alignments are not staged here: equal names are no concern
    sheet.loc[len(sheet)] = ["R1b", "I1", "rna", "/b/aligned.bam"]
    args = ["--dna-vcf", str(tmp_path / "dna.vcf.gz"), "--rna-dir", str(tmp_path), "--out", str(tmp_path / "o.tsv")]
    cli.main(["dna-rna", "--samplesheet", _sheet_csv(tmp_path, sheet)] + args)
    assert len(pd.read_csv(tmp_path / "o.tsv", sep="\t")) == 6
    sheet.loc[sheet["sample"] == "R1", "file"] = "https://example.org/calls/r0.bcf"   # r0.vcf.gz and r0.bcf would share one staged file
    with pytest.raises(SystemExit, match="r0"):
        cli.main(["dna-rna", "--samplesheet", _sheet_csv(tmp_path, sheet)] + args)


def test_simulate_rna_calls_need_genotypes(tmp_path):
    import pytest
    from spiritqc import cli
    with pytest.raises(SystemExit, match="genotypes-at"):
        cli.main(["simulate", "--outdir", str(tmp_path), "--rna-calls-at", "https://example.org/rna"])
