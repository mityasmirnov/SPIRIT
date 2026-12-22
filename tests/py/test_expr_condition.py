"""The `condition` column (tissue, treatment) inside the expression matching: every step runs within one condition, so a
large tissue effect makes neither a false MATCH nor a false MISMATCH. Synthetic data only."""
import numpy as np
import pandas as pd
import pytest

from spiritqc import cli, expr

SWAP = ["R_B_03", "R_B_04"]


def two_tissues(seed=0, genes=600, n_a=20, n_b=12, effect=3.0):
    """RNA and protein of n_a individuals in tissue A and of the first n_b of them in tissue B, a large per-gene tissue
    effect, protein replicates of three individuals in tissue A, and one planted RNA swap in tissue B."""
    rng = np.random.default_rng(seed)
    person = rng.normal(0, 0.6, (genes, n_a))
    tissue = {"A": rng.normal(0, effect, genes), "B": rng.normal(0, effect, genes)}
    rows, mats = [], {"rna": {}, "protein": {}}
    for t, n in (("A", n_a), ("B", n_b)):
        for i, mod in [(i, m) for i in range(n) for m in ("rna", "protein")] + [(i, "protein") for i in range(3) if t == "A"]:
            s = f"{mod[0].upper()}_{t}_{i:02d}"
            s += "_rep" if s in mats[mod] else ""
            mats[mod][s] = person[:, i] + tissue[t] + rng.normal(0, 0.5, genes)
            rows.append({"sample": s, "individual": f"I{i:02d}", "family": "", "father": "", "mother": "", "sex": "", "modality": mod, "condition": t})
    g = [f"g{i}" for i in range(genes)]
    rna, prot = pd.DataFrame(mats["rna"], index=g), pd.DataFrame(mats["protein"], index=g)
    rna[SWAP] = rna[SWAP[::-1]].to_numpy()
    return pd.DataFrame(rows), rna, prot


def maps(sheet):
    return dict(zip(sheet["sample"], sheet["individual"])), dict(zip(sheet["sample"], sheet["condition"]))


def test_pairs_match_within_a_tissue_and_the_tissue_effect_makes_no_false_call():
    sheet, rna, prot = two_tissues()
    individual, condition = maps(sheet)
    pairs = cli.expected_pairs(sheet, "rna", "protein")
    assert len(pairs) == 20 + 3 + 12                       # within a tissue only, replicates included

    # all conditions in one background: the tissue alone lifts a wrong pair far over the MATCH cut-off, so the planted
    # swap is not called, and correct pairs lose their MATCH
    mixed = expr.match(rna, prot, pairs, log_a=False, log_b=False, individual=individual).set_index("sample_a")
    assert (mixed.loc[SWAP, "call"] != "MISMATCH").all() and (mixed.loc[SWAP, "z"] > 4).all()
    assert (mixed.drop(SWAP).call != "MATCH").any()

    out = expr.match(rna, prot, pairs, log_a=False, log_b=False, individual=individual, condition=condition)
    assert len(out) == len(pairs) and out.n_features.eq(600).all()
    assert (out.best_partner.map(condition) == out.sample_a.map(condition)).all()      # no partner from the other tissue
    bad = out[out.call != "MATCH"].set_index("sample_a")
    assert set(bad.index) == set(SWAP) and (bad.call == "MISMATCH").all()               # the swap, and nothing else
    assert bad.at["R_B_03", "best_partner"] == "P_B_04" and bad.at["R_B_04", "best_partner"] == "P_B_03"


def test_one_matrix_replicates_within_a_tissue_and_no_duplicate_across_tissues():
    sheet, _, prot = two_tissues()
    individual, condition = maps(sheet)
    pairs = cli.expected_pairs(sheet, "protein", "protein")
    assert sorted(pairs.sample_a) == ["P_A_00", "P_A_01", "P_A_02"]                     # the two tissues of one person are no pair
    # without the condition, files of the smaller tissue look like duplicates of each other (conflict class 8)
    assert (expr.match(prot, prot, pairs, log_a=False, log_b=False, individual=individual).conflict == 8).any()
    out = expr.match(prot, prot, pairs, log_a=False, log_b=False, individual=individual, condition=condition)
    assert len(out) == 3 and (out.call == "MATCH").all()


def test_no_condition_or_one_condition_changes_nothing():
    sheet, rna, prot = two_tissues()
    sheet = sheet[sheet.condition == "A"]
    rna, prot = rna[[c for c in rna if "_A_" in c]], prot[[c for c in prot if "_A_" in c]]
    individual, condition = maps(sheet)
    pairs = cli.expected_pairs(sheet, "rna", "protein")
    kw = dict(log_a=False, log_b=False, individual=individual)
    ref = expr.match(rna, prot, pairs, **kw)
    pd.testing.assert_frame_equal(expr.match(rna, prot, pairs, condition=condition, **kw), ref)
    # columns the map does not name stay in the background while there is one condition
    part = {s: c for s, c in condition.items() if not s.endswith("_19")}
    pd.testing.assert_frame_equal(expr.match(rna, prot, pairs, condition=part, **kw), ref)
    pd.testing.assert_frame_equal(expr.match(prot, prot, cli.expected_pairs(sheet, "protein", "protein"), condition=condition, **kw),
                                  expr.match(prot, prot, cli.expected_pairs(sheet, "protein", "protein"), **kw))


def test_number_of_pcs_follows_all_files_not_one_condition(monkeypatch):
    """The components come from all files with the number from the total: a small condition is not treated as a small study of its own."""
    seen = []
    monkeypatch.setattr(expr, "remove_pcs", lambda z, k: seen.append((z.shape[1], k)) or z)
    rng = np.random.default_rng(0)
    cols = [f"a{i}" for i in range(40)] + [f"b{i}" for i in range(20)]
    m = pd.DataFrame(rng.normal(size=(250, 60)), index=[f"g{i}" for i in range(250)], columns=cols)
    pair = pd.DataFrame({"sample_a": ["a0", "b0"], "sample_b": ["a1", "b1"]})
    condition = {c: c[0] for c in cols}
    expr.match(m, m, pair, log_a=False, log_b=False)
    expr.match(m, m, pair, log_a=False, log_b=False, condition=condition)
    assert seen == [(60, 1), (60, 1)]
    # an explicit number is capped at a quarter of the files, once, with a warning
    with pytest.warns(UserWarning, match="pcs capped at 15") as w:
        expr.match(m, m, pair.head(1), log_a=False, log_b=False, condition=condition, pcs=40)
    assert seen[2:] == [(60, 15)] and len(w) == 1


def test_pairs_without_a_common_condition_are_reported_not_dropped(tmp_path):
    sheet, rna, prot = two_tissues()
    # one more individual with RNA in tissue A and a proteome in tissue B only
    rna["R_A_90"], prot["P_B_90"] = rna["R_A_19"].to_numpy()[::-1], prot["P_B_00"].to_numpy()[::-1]
    extra = pd.DataFrame({"sample": ["R_A_90", "P_B_90"], "individual": "I90", "modality": ["rna", "protein"], "condition": ["A", "B"]})
    sheet = pd.concat([sheet, extra], ignore_index=True).fillna("")
    rna.to_csv(tmp_path / "rna.tsv", sep="\t")
    prot.to_csv(tmp_path / "prot.tsv", sep="\t")

    def run(sh):
        sh.to_csv(tmp_path / "sheet.csv", index=False)
        cli.main(["expr-match", "--samplesheet", str(tmp_path / "sheet.csv"), "--matrix-a", str(tmp_path / "rna.tsv"), "--matrix-b",
                  str(tmp_path / "prot.tsv"), "--modality-a", "rna", "--modality-b", "protein", "--out", str(tmp_path / "rp.tsv")])
        return pd.read_csv(tmp_path / "rp.tsv", sep="\t")

    out = run(sheet)                                                   # the condition column reaches the matching
    assert len(out) == 36 and (out.call == "MATCH").sum() == 33
    assert set(out.sample_a[out.call == "MISMATCH"]) == set(SWAP)
    lone = out[out.sample_a == "R_A_90"]
    assert lone.sample_b.tolist() == ["P_B_90"] and lone.call.tolist() == ["NOT_TESTABLE"]

    # a condition for the RNA only: no pair is comparable, and every pair is listed as such
    out = run(sheet.assign(condition=sheet.condition.where(sheet.modality == "rna", "")))
    assert len(out) == len(cli.expected_pairs(sheet.drop(columns="condition"), "rna", "protein")) and (out.call == "NOT_TESTABLE").all()
