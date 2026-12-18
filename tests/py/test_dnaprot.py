"""DNA-protein identity on a synthetic study: the own proteome is found, a swapped label is not called MATCH."""
import gzip

import numpy as np
import pandas as pd

from spiritqc import dnaprot, simulate


def prepared(tmp_path):
    st = simulate.dnaprot_study()
    dnaprot.prepare(str(tmp_path / "prep"), **st)
    return dnaprot.Prepared(str(tmp_path / "prep")), st


def test_cv_finds_the_own_proteome(tmp_path):
    P, _ = prepared(tmp_path)
    S = dnaprot.cv_pairs(P, seeds=(46,), log=lambda *a: None)
    assert set(S.columns) >= {"A_gene_llr", "A_gene_n", "B_lof_negz_hom", "same", "same_plex", "fold"}
    tab, auc = dnaprot.per_person(S)
    assert auc > 0.95 and tab.top1_plex.mean() > 0.85, (auc, tab.top1_plex.mean())
    assert dnaprot.route_table(S).loc["A_gene", "auc"] > 0.95


def test_swapped_label_is_not_called_match(tmp_path):
    P, st = prepared(tmp_path)
    S = dnaprot.cv_pairs(P, seeds=(46, 47), log=lambda *a: None)
    spec = dnaprot.fit(P, S, str(tmp_path / "model"))
    O = dnaprot.score(P, str(tmp_path / "model"), P.samples, list(st["proteomes"].proteome), log=lambda *a: None)
    ann = pd.DataFrame({"dna_sample": P.samples, "proteome": list(st["proteomes"].proteome)})
    ann.loc[5, "proteome"] = "P009"  # D005 is recorded with the proteome of another person
    calls = dnaprot.call(O, ann, st["proteomes"], str(tmp_path / "model")).set_index("dna_sample")
    assert calls.at["D005", "call"] != "MATCH"
    others = calls.drop(index="D005")
    assert (others.call == "MATCH").mean() > 0.5


def test_decide():
    c = dnaprot.decide([3, 3, -4, 0], [0, 2.5, 3, 5], [True, True, True, False], 1.8, -2.6, 2.0)
    assert list(c) == ["MATCH", "AMBIGUOUS", "MISMATCH", "AMBIGUOUS"]  # margin; own score below T_mismatch; not testable


def test_vcf_reader(tmp_path):
    p = tmp_path / "t.vcf.gz"
    with gzip.open(p, "wt") as f:
        f.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\n")
        f.write("chr1\t100\t.\tA\tG\t.\t.\t.\tGT\t0/1\t1/1\n")
        f.write("chr1\t200\t.\tA\tG\t.\t.\t.\tGT\t./.\t0|0\n")
        f.write("chr2\t300\t.\tA\tG\t.\t.\t.\tGT\t0/0\t1|0\n")
    g, samples, sites = dnaprot.read_vcf_dosage(str(p), {("1", 100), ("2", 300)})
    assert samples == ["A", "B"] and sites == [("1", 100), ("2", 300)]
    assert g.tolist() == [[1, 0], [2, 1]]


def test_dnaprot_pairs_enter_the_verdict():
    from spiritqc import verdict
    calls = pd.DataFrame({"dna_sample": ["D1", "D2", "D3", "D4"], "proteome": ["P1", "P2", "P3", "P4"], "score": [4.0, -5.0, 0.5, 0.0],
                          "score_best_other": [0.0, 4.0, 0.4, 0.0], "A_gene_n": [80, 80, 80, 10],
                          "testable": [True, True, True, False], "call": ["MATCH", "MISMATCH", "AMBIGUOUS", "AMBIGUOUS"]})
    pairs = dnaprot.to_pairs(calls)
    assert pairs.call.tolist() == ["MATCH", "MISMATCH", "AMBIGUOUS", "NOT_TESTABLE"]
    sheet = pd.DataFrame({"sample": ["D1", "P1", "D2", "P2", "D3", "P3"], "individual": ["A", "A", "B", "B", "C", "C"],
                          "modality": ["dna", "protein"] * 3, "sex": ""})
    sex = pd.DataFrame({"sample": [], "sex_predicted": [], "conflict": []})
    v = verdict.samples(sheet, pairs, sex, None).set_index("sample")
    assert v.at["D1", "status"] == "pass"
    assert v.at["P2", "status"] == "fail" and "do not match" in v.at["P2", "conflicts"]
    assert v.at["D3", "status"] == "pass"  # an ambiguous DNA-protein score is no reason for a check


def test_call_with_min_proteins(tmp_path):
    P, st = prepared(tmp_path)
    S = dnaprot.cv_pairs(P, seeds=(46,), log=lambda *a: None)
    dnaprot.fit(P, S, str(tmp_path / "model"))
    O = dnaprot.score(P, str(tmp_path / "model"), P.samples[:20], list(st["proteomes"].proteome), log=lambda *a: None)
    ann = pd.DataFrame({"dna_sample": P.samples[:20], "proteome": list(st["proteomes"].proteome)[:20]})
    calls = dnaprot.call(O, ann, P.proteomes, str(tmp_path / "model"), min_proteins=7000)
    assert calls.testable.all() and len(calls) == 20
    assert not dnaprot.call(O, ann, P.proteomes, str(tmp_path / "model"), min_proteins=9000).testable.any()


def test_run_twice_is_identical(tmp_path):
    """Deterministic by design: the same prepared directory gives the same pair scores, model and calls."""
    P, st = prepared(tmp_path)
    S1 = dnaprot.cv_pairs(P, seeds=(46,), log=lambda *a: None)
    S2 = dnaprot.cv_pairs(dnaprot.Prepared(str(tmp_path / "prep")), seeds=(46,), log=lambda *a: None)
    pd.testing.assert_frame_equal(S1, S2)
    s1, s2 = dnaprot.fit(P, S1, str(tmp_path / "m1")), dnaprot.fit(P, S2, str(tmp_path / "m2"))
    assert s1 == s2


def test_bridge_downgrades_a_contradicted_dna_protein_mismatch():
    from spiritqc import verdict
    sheet = pd.DataFrame({"sample": ["D", "R", "P", "D2", "P2"], "individual": ["A", "A", "A", "B", "B"],
                          "modality": ["dna", "rna", "protein", "dna", "protein"], "sex": "", "family": "", "father": "", "mother": ""})
    pairs = pd.DataFrame({"sample_a": ["D", "R", "D2"], "sample_b": ["R", "P", "P2"], "pair_type": ["DNA-RNA", "RNA-PROTEIN expression", "DNA-PROTEIN"],
                          "call": ["MATCH", "MATCH", "MISMATCH"], "conflict": [None, None, 10]})
    pairs = pd.concat([pairs, pd.DataFrame({"sample_a": ["D"], "sample_b": ["P"], "pair_type": ["DNA-PROTEIN"], "call": ["MISMATCH"], "conflict": [10]})], ignore_index=True)
    sex = pd.DataFrame({"sample": [], "sex_predicted": [], "conflict": []})
    v = verdict.samples(sheet, pairs, sex, None).set_index("sample")
    assert v.at["D", "status"] == "check" and "contradicts" in v.at["D", "conflicts"]      # bridged: a check
    assert v.at["D2", "status"] == "fail" and v.at["P2", "status"] == "fail"                # no bridge: stays a failure
