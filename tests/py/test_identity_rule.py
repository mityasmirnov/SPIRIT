"""Same-individual DNA / array identity (conflict 1) and the array modality treated as DNA everywhere (audit 2026-12-22, item 17)."""
import pandas as pd
import pytest

from spiritqc import cli, dna, karyotype, pedigree, relate, verdict

COLS = ["sample", "individual", "family", "father", "mother", "sex", "modality"]
# two individuals, each with an exome-like DNA file, a second DNA file and an array
SHEET = pd.DataFrame([("D1", "I1", "F1", "", "", "", "dna"), ("D1b", "I1", "F1", "", "", "", "dna"), ("A1", "I1", "F1", "", "", "", "array"),
                      ("D2", "I2", "F2", "", "", "", "dna"), ("A2", "I2", "F2", "", "", "", "array"), ("R1", "I1", "F1", "", "", "", "rna")],
                     columns=COLS)


def one_pair(a, b, rel, n=5000, ibs0=0):
    return pd.DataFrame({"sample_a": [a], "sample_b": [b], "relatedness": [rel], "ibs0": [ibs0], "n": [n]})


@pytest.mark.parametrize("rel, n, call, conflict", [
    (1.0, 5000, "MATCH", None),
    (0.8, 5000, "MATCH", None),            # the cut is inclusive
    (0.79, 5000, "AMBIGUOUS", None),
    (0.5, 5000, "AMBIGUOUS", None),        # mismatch_below is exclusive
    (0.4999, 5000, "MISMATCH", 1),
    (0.0, 5000, "MISMATCH", 1),
    (0.99, 299, "NOT_TESTABLE", None),     # too few shared sites: no evidence
    (0.1, 299, "NOT_TESTABLE", None),      # ... in either direction
    (0.99, 300, "MATCH", None),
    (0.99, 0, "NOT_TESTABLE", None),
])
@pytest.mark.parametrize("a, b, pair_type", [("D1", "D1b", "DNA-DNA"), ("D1", "A1", "ARRAY-DNA"), ("A1", "D1", "ARRAY-DNA")])
def test_two_files_of_one_individual(rel, n, call, conflict, a, b, pair_type):
    out = dna.pair_calls(one_pair(a, b, rel, n), SHEET)
    assert len(out) == 1
    r = out.iloc[0]
    assert (r.sample_a, r.sample_b, r.pair_type, r.expected, r.call) == (a, b, pair_type, "same", call)
    assert (r.conflict == conflict) if conflict else pd.isna(r.conflict)
    assert r.n_sites == n and r.relatedness == rel


def test_cuts_are_parameters():
    assert dna.pair_calls(one_pair("D1", "A1", 0.6), SHEET, mismatch_below=0.7).call.item() == "MISMATCH"
    assert dna.pair_calls(one_pair("D1", "A1", 0.99, 299), SHEET, min_sites=200).call.item() == "MATCH"


def test_somalier_text_columns_give_the_same_calls():
    """somalier tables are read as text (dna._read): the rule converts them."""
    out = dna.pair_calls(one_pair("A1", "D1", 0.3, 4000, 10).astype(str), SHEET)
    assert out.call.item() == "MISMATCH" and out.conflict.item() == 1 and out.n_sites.item() == 4000


@pytest.mark.parametrize("a, b, pair_type", [("D1", "D2", "DNA-DNA"), ("D1", "A2", "ARRAY-DNA"), ("A1", "A2", "ARRAY-ARRAY")])
def test_two_individuals_with_one_genotype(a, b, pair_type):
    out = dna.pair_calls(one_pair(a, b, 0.95), SHEET)
    assert out[["pair_type", "expected", "observed", "call", "conflict"]].values.tolist() == [[pair_type, "different", "same", "MISMATCH", 2]]
    # below the site minimum a pair of different individuals is not reported at all
    assert dna.pair_calls(one_pair(a, b, 0.95, 299), SHEET).empty


def test_unrelated_files_of_different_individuals_give_no_row():
    assert dna.pair_calls(one_pair("D1", "A2", 0.02, 5000, 350), SHEET).empty


def test_files_outside_the_sheet_are_ignored():
    assert dna.pair_calls(one_pair("D1", "NOT_IN_SHEET", 0.99), SHEET).empty


def test_parent_child_through_an_array_file():
    sheet = pd.DataFrame([("AP", "P", "F", "", "", "", "array"), ("DC", "C", "F", "P", "", "", "dna")], columns=COLS)
    ok = dna.pair_calls(one_pair("AP", "DC", 0.5), sheet).iloc[0]
    assert (ok.pair_type, ok.expected, ok.call) == ("ARRAY-DNA", "parent-child", "MATCH") and pd.isna(ok.conflict)
    bad = dna.pair_calls(one_pair("AP", "DC", 0.05), sheet).iloc[0]
    assert (bad.call, bad.conflict) == ("MISMATCH", 3)


# ---------------------------------------------------------------- the array modality counts as DNA in every step

def somalier_samples(ids, x_het, y_depth):
    return pd.DataFrame({"#family_id": "F", "sample_id": ids, "depth_mean": 30.0, "n_het": 4000, "n_hom_ref": 8000, "n_hom_alt": 3000,
                         "X_n": 300, "X_het": x_het, "Y_depth_mean": y_depth, "Y_n": 60})


def test_dna_run_calls_sex_for_array_files_and_not_for_rna(tmp_path):
    sheet = SHEET.assign(sex=["male", "male", "female", "female", "female", "male"])   # A1 is recorded female, its genotype is male
    somalier_samples(list(SHEET["sample"]), [10, 10, 10, 100, 100, 100], [15.0, 15.0, 15.0, 0.2, 0.2, 0.2]).to_csv(tmp_path / "s.tsv", sep="\t", index=False)
    pairs = pd.concat([one_pair("D1", "A1", 0.99), one_pair("D1", "D1b", 0.2), one_pair("D1", "R1", 0.99)]).rename(columns={"sample_a": "#sample_a"})
    pairs.to_csv(tmp_path / "p.tsv", sep="\t", index=False)
    out = dna.run(str(tmp_path / "p.tsv"), str(tmp_path / "s.tsv"), sheet)
    sex = out["sex"].set_index("sample")
    assert set(sex.index) == {"D1", "D1b", "A1", "D2", "A2"}                         # DNA and array files; the RNA file has no DNA sex
    assert sex.sex_predicted.to_dict() == {"D1": "male", "D1b": "male", "A1": "male", "D2": "female", "A2": "female"}
    assert sex.at["A1", "conflict"] == 5 and sex.conflict.notna().sum() == 1
    calls = out["pairs"].set_index(["sample_a", "sample_b"])
    assert calls.pair_type.to_dict() == {("D1", "A1"): "ARRAY-DNA", ("D1", "D1b"): "DNA-DNA", ("D1", "R1"): "DNA-RNA"}
    assert calls.call.to_dict() == {("D1", "A1"): "MATCH", ("D1", "D1b"): "MISMATCH", ("D1", "R1"): "MATCH"}
    assert calls.at[("D1", "D1b"), "conflict"] == 1


def test_relate_combine_lets_the_tool_decide_array_pairs():
    tool = pd.DataFrame({"sample_a": ["D1"], "sample_b": ["A1"], "relatedness": [0.99], "ibs0": [0], "n": [1000]})
    som = pd.DataFrame({"sample_a": ["D1", "D1", "A1"], "sample_b": ["A1", "R1", "R1"], "relatedness": [0.2, 1.0, 0.97],
                        "ibs0": [0, 0, 1], "n": [800, 300, 310]})
    out = relate.combine(tool, som, SHEET).set_index(["sample_a", "sample_b"])
    assert out.relatedness.to_dict() == {("D1", "A1"): 0.99, ("D1", "R1"): 1.0, ("A1", "R1"): 0.97}   # somalier keeps only pairs with the RNA


def test_verdict_fails_both_files_of_a_conflict_1_pair():
    pairs = dna.pair_calls(pd.concat([one_pair("D1", "A1", 0.1), one_pair("D2", "A2", 0.99), one_pair("D1", "D1b", 0.6)]), SHEET)
    sex = pd.DataFrame({"sample": ["D1", "A1", "R1"], "sex_predicted": ["male", "male", "male"], "conflict": None})
    v = verdict.samples(SHEET, pairs, sex, None).set_index("sample")
    assert v.loc[["D1", "A1"], "status"].tolist() == ["fail", "fail"]
    assert v.at["A1", "conflicts"] == dna.CONFLICTS[1] and v.at["A1", "identity"] == "MISMATCH"
    assert v.at["D1b", "status"] == "check" and v.at["D1b", "identity"] == "AMBIGUOUS" and v.at["D1b", "conflicts"] == ""
    assert v.loc[["D2", "A2"], "status"].tolist() == ["pass", "pass"] and v.loc[["D2", "A2"], "identity"].tolist() == ["MATCH", "MATCH"]
    assert v.at["R1", "status"] == "pass" and v.at["R1", "n_pairs"] == 0
    assert v.at["D1", "sex_by_modality"] == "array=male; dna=male; rna=male"


def test_verdict_array_sex_against_rna_sex_is_a_hard_conflict():
    sex = pd.DataFrame({"sample": ["A1", "R1"], "sex_predicted": ["male", "female"], "conflict": None})
    v = verdict.samples(SHEET, pd.DataFrame(columns=["sample_a", "sample_b", "call"]), sex, None).set_index("sample")
    assert v.loc[["A1", "R1"], "conflicts"].tolist() == [dna.CONFLICTS[7]] * 2 and v.loc[["A1", "R1"], "status"].tolist() == ["fail", "fail"]
    assert v.at["D1", "status"] == "pass"          # a file without a sex call of its own is not blamed


def test_karyotype_y_from_an_array_file_is_high_confidence():
    sheet = SHEET[SHEET["sample"].isin(["A1", "R1"])]
    sex = pd.DataFrame({"sample": ["A1", "R1"], "x_het_ratio": [0.6, None], "y_depth_ratio": [0.4, None], "xist_high": ["", "yes"], "y_high": ["", ""]})
    assert karyotype.flag(sex, sheet)[["karyotype", "confidence"]].values.tolist() == [["XXY-like", "high"]]


def test_pedigree_uses_an_array_file_as_the_dna_of_an_individual():
    sheet = pd.DataFrame([("AP", "P", "F", "", "", "male", "array"), ("DC", "C", "F", "", "", "male", "dna"), ("RC", "C", "F", "", "", "male", "rna")],
                         columns=COLS)
    assert pedigree.individuals(sheet, None).dna_sample.to_dict() == {"C": "DC", "P": "AP"}
    _, rev = pedigree.review(sheet, one_pair("AP", "DC", 0.5), None)
    assert rev[["issue", "individual_a", "individual_b"]].values.tolist() == [["first-degree relatives not recorded", "C", "P"]]


def test_sheet_reader_accepts_array_in_any_case(tmp_path):
    f = tmp_path / "s.csv"
    f.write_text(",".join(COLS) + "\nA1,I1,F1,,,,Array\nD1,I1,F1,,,,DNA\n")
    s = cli.read_sheet(str(f))
    assert s.modality.tolist() == ["array", "dna"]
    assert cli.expected_pairs(s, "array", "dna").values.tolist() == [["A1", "D1"]]
