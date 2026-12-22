"""Degenerate inputs give NOT_TESTABLE or a clear message, never a false failure or a traceback (audit 2026-12-22, items 3-5)."""
import numpy as np
import pandas as pd
import pytest

from spiritqc import cli, dna, expr


def test_two_sample_matrix_is_not_a_mismatch():
    a = pd.DataFrame(np.random.default_rng(0).normal(size=(300, 2)), columns=["x1", "x2"], index=[f"g{i}" for i in range(300)])
    out = expr.match(a, a.copy(), pd.DataFrame({"sample_a": ["x1"], "sample_b": ["x2"]}), log_a=False, log_b=False, min_features=100)
    assert out.call.iloc[0] != "MISMATCH"


def test_no_spread_is_not_a_mismatch():
    g = [f"g{i}" for i in range(300)]
    a = pd.DataFrame(np.ones((300, 6)), index=g, columns=[f"s{i}" for i in range(6)])
    out = expr.match(a, a.copy(), pd.DataFrame({"sample_a": ["s0"], "sample_b": ["s1"]}), log_a=False, log_b=False, min_features=100)
    assert out.call.iloc[0] != "MISMATCH"


def test_pcs_larger_than_rank_is_capped():
    rng = np.random.default_rng(1)
    g = [f"g{i}" for i in range(400)]
    base = rng.normal(size=(400, 30))
    a = pd.DataFrame(base, index=g, columns=[f"s{i}" for i in range(30)])
    b = pd.DataFrame(base + rng.normal(scale=0.2, size=base.shape), index=g, columns=[f"t{i}" for i in range(30)])
    pairs = pd.DataFrame({"sample_a": [f"s{i}" for i in range(30)], "sample_b": [f"t{i}" for i in range(30)]})
    with pytest.warns(UserWarning):
        out = expr.match(a, b, pairs, log_a=False, log_b=False, pcs=500, min_features=100)
    assert (out.call == "MATCH").mean() > 0.8


def test_nan_ibs0_is_no_failure():
    sheet = pd.DataFrame({"sample": ["P", "C"], "individual": ["IP", "IC"], "family": ["F", "F"], "father": ["", "IP"], "mother": ["", ""],
                          "sex": ["", ""], "modality": ["dna", "dna"]})
    pairs = pd.DataFrame({"sample_a": ["P"], "sample_b": ["C"], "relatedness": [0.5], "ibs0": [np.nan], "n": [5000]})
    out = dna.pair_calls(pairs, sheet, 300)
    assert not (out.call == "MISMATCH").any()


def test_sheet_with_duplicates_or_unknown_modality_is_refused(tmp_path):
    f = tmp_path / "s.csv"
    f.write_text("sample,individual,family,father,mother,sex,modality\nA,I,,,,,dna\nA,I,,,,,rna\n")
    with pytest.raises(SystemExit):
        cli.read_sheet(str(f))
    f.write_text("sample,individual,family,father,mother,sex,modality\nA,I,,,,,tissue\n")
    with pytest.raises(SystemExit):
        cli.read_sheet(str(f))


def test_protein_sex_male_called_female_raises_no_check_but_female_called_male_does():
    from spiritqc import verdict
    n = 30   # 30 recorded-male files, none called male: protein sex is uncalibrated there
    sheet = pd.DataFrame({"sample": ["P1", "P2"] + [f"M{i}" for i in range(n)], "individual": ["A", "B"] + [f"M{i}" for i in range(n)],
                          "modality": "protein", "sex": ["male", "female"] + ["male"] * n, "family": "", "father": "", "mother": ""})
    sex = pd.DataFrame({"sample": ["P1", "P2"] + [f"M{i}" for i in range(n)], "sex_predicted": ["female", "male"] + ["female"] * n,
                        "sex_recorded": ["male", "female"] + ["male"] * n, "conflict": [5] * (n + 2), "reliability": "low"})
    v = verdict.samples(sheet, pd.DataFrame(columns=["sample_a", "sample_b", "call", "conflict", "pair_type"]), sex, None).set_index("sample")
    assert v.at["P1", "status"] == "pass"          # recorded male, called female: no evidence
    assert v.at["P2", "status"] == "check"         # recorded female, called male: still a check


def test_dnarna_skips_alignment_rows(tmp_path):
    import gzip
    from spiritqc import dnarna
    with gzip.open(tmp_path / "d.vcf.gz", "wt") as f:
        f.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tD\n1\t100\t.\tA\tC\t.\tPASS\t.\tGT\t0/1\n")
    dos, samples, key = dnarna.read_dna_matrix(str(tmp_path / "d.vcf.gz"))
    sheet = pd.DataFrame({"sample": ["D", "R"], "individual": ["I", "I"], "modality": ["dna", "rna"], "file": ["", str(tmp_path / "r.bam")]})
    open(tmp_path / "r.bam", "wb").write(b"\x1f\x8b\x08\x04\x00\x00\x00\x00\xff\xfe")     # binary, not text
    assert len(dnarna.call(sheet, dos, samples, key)) == 0                                # no crash, row ignored


def test_uncalibrated_protein_sex_is_said_and_thresholds_are_parameters():
    from spiritqc import verdict
    n = 30
    sheet = pd.DataFrame({"sample": [f"M{i}" for i in range(n)], "individual": [f"M{i}" for i in range(n)], "modality": "protein", "sex": "male",
                          "family": "", "father": "", "mother": ""})
    sex = pd.DataFrame({"sample": sheet["sample"], "sex_predicted": "female", "sex_recorded": "male", "conflict": 5, "reliability": "low"})
    empty = pd.DataFrame(columns=["sample_a", "sample_b", "call", "conflict", "pair_type"])
    v = verdict.samples(sheet, empty, sex, None)
    assert (v.status == "pass").all() and v.notes.str.contains("not calibrated in this matrix").all() and v.notes.str.contains("30 recorded males").all()
    strict = verdict.samples(sheet, empty, sex, None, protein_sex_min_males=100)     # fewer males than the threshold: the check stays
    assert (strict.status == "check").all() and (strict.notes == "").all()
