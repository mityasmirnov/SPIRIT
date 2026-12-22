import pandas as pd

from spiritqc import dna




def test_ancestry_needs_enough_called_sites():
    anc = pd.DataFrame({"sample_id": ["A", "B", "C"], "predicted_ancestry": ["EUR", "EUR", "EAS"]})
    sheet = pd.DataFrame({"sample": ["A", "B", "C"], "ancestry": ["EUR", "EAS", "EAS"]})
    rate = pd.Series({"A": 0.99, "B": 0.4, "C": 0.95})
    out = dna.ancestry_conflicts(anc, sheet, rate, 0.8).set_index("sample")
    assert out.at["B", "predicted_ancestry"] == "NOT_TESTABLE" and pd.isna(out.at["B", "conflict"])  # exome-only: no call, no false conflict
    assert pd.isna(out.at["A", "conflict"]) and pd.isna(out.at["C", "conflict"])
    assert dna.ancestry_conflicts(anc, sheet, pd.Series({"A": 1.0, "B": 1.0, "C": 1.0})).set_index("sample").at["B", "conflict"] == 6


def test_karyotype_pattern_is_a_check_not_a_sex_error():
    from spiritqc import karyotype, verdict
    sheet = pd.DataFrame({"sample": ["D1", "R1", "D2", "R2"], "individual": ["A", "A", "B", "B"], "modality": ["dna", "rna"] * 2,
                          "sex": ["male", "male", "female", "female"], "family": "", "father": "", "mother": ""})
    sex = pd.DataFrame({"sample": ["D1", "R1", "D2", "R2"], "x_het_ratio": [0.6, None, 0.6, None], "y_depth_ratio": [None] * 4,
                        "xist_high": ["", "yes", "", "yes"], "y_high": ["", "yes", "", "no"],
                        "sex_predicted": ["female", "male", "female", "female"], "conflict": [5, None, None, None]})
    k = karyotype.flag(sex, sheet)
    assert k.individual.tolist() == ["A"] and k.karyotype.iloc[0] == "XXY-like"   # two X (DNA, XIST) and Y (RNA)
    pairs = pd.DataFrame(columns=["sample_a", "sample_b", "call", "conflict", "pair_type"])
    v = verdict.samples(sheet, pairs, sex, None).set_index("sample")
    assert v.at["D1", "status"] == "check" and "karyotype" in v.at["D1", "conflicts"] and "differs" not in v.at["D1", "conflicts"]
    assert v.at["D2", "status"] == "pass"


def test_extra_x_origin_paternal_and_maternal():
    from spiritqc import karyotype
    import numpy as np
    rng = np.random.default_rng(0)
    pos = np.arange(3_000_000, 3_000_000 + 400)
    rows = []
    for i, p in enumerate(pos):   # paternal origin: the child carries father's X and one maternal X
        k = i % 4
        if k == 0:   rows.append((p, "0/1", "1/1", "./.", ))                 # A: mother alt, father ref: child het
        elif k == 1: rows.append((p, "0/1", "./.", "1/1"))                    # B: father alt: child het
        elif k == 2: rows.append((p, "0/1" if rng.random() < 0.5 else "./.", "0/1", "./."))   # C: half het
        else:        rows.append((p, "1/1", "1/1", "1/1"))
    pat = pd.DataFrame(rows, columns=["pos", "child", "mother", "father"])
    assert karyotype.extra_x_origin(pat)["origin"].startswith("paternal")
    mat = pat.copy()   # maternal meiosis I: het at every mother-het site, no father allele
    mat.loc[(mat.mother == "1/1") & (mat.father == "./."), "child"] = "1/1"
    mat.loc[(mat.father == "1/1") & (mat.mother == "./."), "child"] = "./."
    mat.loc[(mat.mother == "0/1") & (mat.father == "./."), "child"] = "0/1"
    assert karyotype.extra_x_origin(mat)["origin"].startswith("maternal")
