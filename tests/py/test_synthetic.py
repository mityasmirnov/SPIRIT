"""End to end on the synthetic study: every planted error is found, and no clean sample fails."""
import pandas as pd

from spiritqc import cli


def test_planted_errors_found_and_clean_samples_pass(tmp_path):
    d = tmp_path
    s = str(d / "samplesheet.csv")
    cli.main(["simulate", "--outdir", str(d)])
    cli.main(["expr-match", "--samplesheet", s, "--matrix-a", str(d / "rna_counts.tsv"), "--matrix-b",
              str(d / "protein_log2.tsv"), "--modality-a", "rna", "--modality-b", "protein", "--log-a", "--out", str(d / "rp.tsv")])
    cli.main(["expr-match", "--samplesheet", s, "--matrix-a", str(d / "protein_log2.tsv"), "--modality-a", "protein",
              "--modality-b", "protein", "--out", str(d / "pp.tsv")])
    cli.main(["expr-sex", "--samplesheet", s, "--matrix", str(d / "rna_counts.tsv"), "--modality", "rna", "--log", "--out", str(d / "rs.tsv")])
    cli.main(["expr-sex", "--samplesheet", s, "--matrix", str(d / "protein_log2.tsv"), "--modality", "protein", "--out", str(d / "ps.tsv")])
    cli.main(["dna", "--samplesheet", s, "--pairs", str(d / "somalier.pairs.tsv"), "--samples",
              str(d / "somalier.samples.tsv"), "--prefix", str(d / "t")])
    cli.main(["verdict", "--samplesheet", s, "--pairs", str(d / "rp.tsv"), str(d / "pp.tsv"), str(d / "t.dna_pairs.tsv"),
              "--sex", str(d / "rs.tsv"), str(d / "ps.tsv"), str(d / "t.dna_sex.tsv"), "--prefix", str(d / "spirit")])
    v = pd.read_csv(d / "spirit.samples.tsv", sep="\t").set_index("sample")

    # planted: RNA swap of SYN20 / SYN21, a replicate of SYN01 that is SYN22 (so it duplicates PROT_SYN22),
    # recorded-sex error of SYN23 (protein sex: low reliability, so only a check), one DNA mix-up (SYN22 and SYN23)
    expected_fail = {"RNA_SYN20", "RNA_SYN21", "PROT_SYN20", "PROT_SYN21", "RNA_SYN01", "PROT_SYN01", "PROT_SYN01_rep",
                     "PROT_SYN22", "RNA_SYN23", "DNA_SYN23", "DNA_SYN22"}
    assert set(v.index[v.status == "fail"]) == expected_fail
    assert v.at["PROT_SYN23", "status"] == "check" and "low reliability" in v.at["PROT_SYN23", "conflicts"]
    assert "same expression profile" in v.at["PROT_SYN22", "conflicts"]
    # RNA_SYN22's best protein partner is the mislabelled replicate (truly SYN22, recorded as SYN01): a check
    assert v.at["RNA_SYN22", "status"] == "check"
    assert (v.drop(index=list(expected_fail) + ["PROT_SYN23", "RNA_SYN22"]).status == "pass").all()
    assert "molecular sex differs" in v.at["DNA_SYN23", "conflicts"]
    assert "same genotype" in v.at["DNA_SYN22", "conflicts"]
    rp = pd.read_csv(d / "rp.tsv", sep="\t").set_index("sample_a")
    assert rp.at["RNA_SYN20", "best_partner"] == "PROT_SYN21"  # the swap partner is reported


def test_sex_discordant_between_modalities():
    from spiritqc import verdict
    sheet = pd.DataFrame({"sample": ["D", "R", "P"], "individual": "X", "modality": ["dna", "rna", "protein"], "sex": ""})
    sex = pd.DataFrame({"sample": ["D", "R", "P"], "sex_predicted": ["male", "male", "female"], "conflict": None})
    pairs = pd.DataFrame(columns=["sample_a", "sample_b", "call"])
    v = verdict.samples(sheet, pairs, sex, None).set_index("sample")
    assert (v.status == "fail").all()
    assert v.at["D", "sex_by_modality"] == "dna=male; protein=female; rna=male"
    assert "differs between modalities" in v.at["P", "conflicts"]


def test_freemix_marks_check(tmp_path):
    from spiritqc import verdict
    f = tmp_path / "D.selfSM"
    f.write_text("#SEQ_ID\tRG\tCHIP_ID\t#SNPS\t#READS\tAVG_DP\tFREEMIX\nDefaultSampleName\tNA\tNA\t1000\t5000\t5.0\t0.08\n")
    sheet = pd.DataFrame({"sample": ["D"], "individual": "X", "modality": ["dna"], "sex": ""})
    sex = pd.DataFrame({"sample": ["D"], "sex_predicted": ["male"], "conflict": None})
    v = verdict.samples(sheet, pd.DataFrame(columns=["sample_a", "sample_b", "call"]), sex, None,
                        freemix=cli.read_freemix([str(f)])).set_index("sample")
    assert v.at["D", "freemix"] == 0.08 and v.at["D", "status"] == "check"


def test_verdict_with_contamination_only(tmp_path):
    (tmp_path / "s.csv").write_text("sample,individual,family,father,mother,sex,modality\nD,X,,,,,dna\n")
    (tmp_path / "D.selfSM").write_text("#SEQ_ID\tFREEMIX\nDefaultSampleName\t0.001\n")
    cli.main(["verdict", "--samplesheet", str(tmp_path / "s.csv"), "--freemix", str(tmp_path / "D.selfSM"),
              "--prefix", str(tmp_path / "v")])
    v = pd.read_csv(tmp_path / "v.samples.tsv", sep="\t")
    assert v.status.tolist() == ["pass"] and v.identity.tolist() == ["NOT_TESTABLE"]


def test_dna_sex_without_y_sites():
    from spiritqc import dna
    s = pd.DataFrame({"sample_id": ["M", "F"], "n_het": 400, "n_hom_ref": 400, "n_hom_alt": 200, "X_n": 100,
                      "X_het": [2, 40], "Y_depth_mean": 0.0, "Y_n": 0, "depth_mean": 30.0})
    assert dna.dna_sex(s).sex_predicted.tolist() == ["male", "female"]


def test_excess_heterozygosity_is_not_relationship_evidence():
    from spiritqc import dna
    sheet = pd.DataFrame({"sample": [f"S{i}" for i in range(30)], "individual": [f"I{i}" for i in range(30)],
                          "family": [f"F{i}" for i in range(30)], "father": "", "mother": "", "sex": "",
                          "modality": "dna"})
    samples = pd.DataFrame({"sample_id": sheet["sample"], "n_het": [3000 + 10 * i for i in range(29)] + [6000],
                            "n_hom_ref": 5000, "n_hom_alt": 2000, "X_n": 100, "X_het": 40, "Y_depth_mean": 0.0,
                            "Y_n": 0, "depth_mean": 0.0})
    qc = dna.dna_sex(samples)
    assert qc.excess_heterozygosity.tolist() == [False] * 29 + [True]
    pairs = pd.DataFrame({"sample_a": "S29", "sample_b": [f"S{i}" for i in range(29)], "relatedness": 0.5,
                          "ibs0": 0, "n": 5000})
    assert dna.pair_calls(pairs, sheet, mixed={"S29"}).empty  # a mixture looks related to everyone: no conflicts


def test_person_in_two_families():
    from spiritqc import dna
    sheet = pd.DataFrame({"sample": ["A", "B", "C"], "individual": ["A", "B", "C"], "family": ["F1|F2", "F2", "F3"],
                          "father": "", "mother": "", "sex": "", "modality": "dna"})
    pairs = pd.DataFrame({"sample_a": ["A", "A"], "sample_b": ["B", "C"], "relatedness": 0.5, "ibs0": 0, "n": 5000})
    out = dna.pair_calls(pairs, sheet)
    assert out.sample_b.tolist() == ["C"] and out.conflict.tolist() == [4]


def test_pedigree_review_and_ped():
    from spiritqc import pedigree
    sheet = pd.DataFrame({
        "sample": ["D_F", "D_M", "D_C", "D_S", "D_X"], "individual": ["F", "M", "C", "S", "X"],
        "family": ["A", "A", "A", "A", "B"], "father": ["", "", "F", "", ""], "mother": ["", "", "", "", ""],
        "sex": ["female", "female", "male", "male", "male"], "modality": "dna"})
    pairs = pd.DataFrame({"sample_a": ["D_F", "D_M", "D_C", "D_C", "D_S"] + [f"D_{i}" for i in "FMCSX" for _ in range(0)],
                          "sample_b": ["D_C", "D_C", "D_S", "D_X", "D_X"],
                          "relatedness": [0.5, 0.5, 0.5, 0.5, 0.0], "ibs0": [0, 0, 175, 0, 700], "n": 10000})
    # an unrelated baseline: many unrelated pairs with IBS0 fraction 0.07
    base = pd.DataFrame({"sample_a": "U1", "sample_b": [f"U{i}" for i in range(2, 60)], "relatedness": 0.0,
                         "ibs0": 700, "n": 10000})
    sex = pd.DataFrame({"sample": ["D_F", "D_M", "D_C"], "sex_predicted": ["male", "female", "male"], "conflict": None})
    ped, rev = pedigree.review(sheet, pd.concat([pairs, base]), sex)
    issues = set(zip(rev.issue, rev.individual_a, rev.individual_b))
    assert ("sex", "F", "") in issues                                 # recorded female, molecular male
    assert ("parent-child not recorded", "C", "M") in issues          # the mother link is missing
    assert ("siblings without shared parents", "C", "S") in issues    # full siblings, parents not recorded alike
    assert ("first-degree across families", "C", "X") in issues
    assert set(ped.individual) == {"F", "M", "C", "S", "X"} and ped.shape[1] == 6
