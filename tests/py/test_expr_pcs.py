"""Principal-component removal in the expression matching: the automatic number, the cap for an explicit number, and a
synthetic study with a strong hidden factor that matches only after the removal. Synthetic data only."""
import warnings

import numpy as np
import pandas as pd
import pytest

from spiritqc import cli, expr


def hidden_factor_study(n=80, genes=600, k=2, replicates=0, seed=0):
    """Individual signal shared by two assays; each assay adds k strong factors (culture, run) with its own sample
    scores, and the second assay repeats the first `replicates` individuals."""
    rng = np.random.default_rng(seed)
    g = [f"g{i}" for i in range(genes)]
    person = rng.normal(0, 0.6, (genes, n))

    def assay(prefix, idx):
        x = person[:, idx] + rng.normal(0, 3, (genes, k)) @ rng.normal(0, 1, (k, len(idx))) + rng.normal(0, 0.5, (genes, len(idx)))
        names = [f"{prefix}{i}" for i in range(n)] + [f"{prefix}{i}_rep" for i in range(len(idx) - n)]
        return pd.DataFrame(x, index=g, columns=names)

    a, b = assay("R", list(range(n))), assay("P", list(range(n)) + list(range(replicates)))
    return a, b, pd.DataFrame({"sample_a": a.columns, "sample_b": b.columns[:n]})


def spy_pcs(monkeypatch):
    seen = []
    monkeypatch.setattr(expr, "remove_pcs", lambda z, k: seen.append(k) or z)
    return seen


def random_matrix(n, prefix, genes=250, seed=0):
    return pd.DataFrame(np.random.default_rng(seed).normal(size=(genes, n)), index=[f"g{i}" for i in range(genes)],
                        columns=[f"{prefix}{i}" for i in range(n)])


@pytest.mark.parametrize("n_a,n_b,k", [(39, 39, 0), (40, 40, 1), (79, 79, 1), (80, 80, 2), (120, 39, 0), (39, 120, 0),
                                        (800, 800, 20), (1000, 1000, 20)])
def test_auto_rule_is_min_20_and_files_over_40(monkeypatch, n_a, n_b, k):
    seen = spy_pcs(monkeypatch)
    expr.match(random_matrix(n_a, "a"), random_matrix(n_b, "b", seed=1), pd.DataFrame({"sample_a": ["a0"], "sample_b": ["b0"]}),
               log_a=False, log_b=False)
    assert seen == [k, k]      # the smaller matrix decides; the same number for both


def test_explicit_pcs_are_capped_at_a_quarter_of_the_files(monkeypatch):
    seen = spy_pcs(monkeypatch)
    a, b, pair = random_matrix(30, "a"), random_matrix(30, "b", seed=1), pd.DataFrame({"sample_a": ["a0"], "sample_b": ["b0"]})
    with pytest.warns(UserWarning, match="pcs capped at 7"):
        expr.match(a, b, pair, log_a=False, log_b=False, pcs=500)
    with warnings.catch_warnings():
        warnings.simplefilter("error")      # at the cap or below: taken as given, no warning
        expr.match(a, b, pair, log_a=False, log_b=False, pcs=7)
        expr.match(a, b, pair, log_a=False, log_b=False, pcs=0)
    assert seen == [7, 7, 7, 7, 0, 0]


def test_remove_pcs_takes_out_a_planted_factor_and_keeps_missing_values():
    rng = np.random.default_rng(2)
    u, v = rng.normal(size=400), rng.normal(size=30)
    z = pd.DataFrame(rng.normal(size=(400, 30)) + 3 * np.outer(u, v), index=[f"g{i}" for i in range(400)], columns=[f"s{i}" for i in range(30)])
    assert expr.remove_pcs(z, 0) is z

    def left(x):       # share of the planted factor still in the matrix
        return np.linalg.norm(u @ np.nan_to_num(x.to_numpy())) / np.linalg.norm(u @ np.nan_to_num(z.to_numpy()))

    assert left(expr.remove_pcs(z, 1)) < 0.05
    assert np.allclose(expr.remove_pcs(z, 1000), 0, atol=1e-8)         # k is clipped to the rank: nothing is left
    z.iloc[5, 3] = z.iloc[77, 11] = np.nan
    out = expr.remove_pcs(z, 1)
    assert np.array_equal(out.isna(), z.isna()) and left(out) < 0.05   # missing values stay missing


def test_hidden_factor_hides_the_pairs_until_pcs_are_removed():
    a, b, pairs = hidden_factor_study()
    without = expr.match(a, b, pairs, log_a=False, log_b=False, pcs=0)
    assert (without.call == "MATCH").mean() < 0.25 and (without.call == "MISMATCH").mean() > 0.4    # correct pairs fail
    auto = expr.match(a, b, pairs, log_a=False, log_b=False)                                        # 80 files: 2 PCs
    assert (auto.call == "MATCH").all() and (auto.best_partner == auto.sample_b).all()
    # a swap stays visible after the removal, with the other half as best partner
    a[["R3", "R4"]] = a[["R4", "R3"]].to_numpy()
    swapped = expr.match(a, b, pairs, log_a=False, log_b=False).set_index("sample_a")
    assert set(swapped.index[swapped.call == "MISMATCH"]) == {"R3", "R4"} and (swapped.call == "MATCH").sum() == 78
    assert swapped.at["R3", "best_partner"] == "P4" and swapped.at["R4", "best_partner"] == "P3"


def test_replicates_within_one_matrix_survive_the_removal():
    _, p, _ = hidden_factor_study(replicates=5, genes=1500)
    pairs = pd.DataFrame({"sample_a": [f"P{i}" for i in range(5)], "sample_b": [f"P{i}_rep" for i in range(5)]})
    individual = {c: c.removesuffix("_rep") for c in p.columns}
    out = expr.match(p, p, pairs, log_a=False, log_b=False, individual=individual)      # 85 files: 2 PCs
    assert (out.call == "MATCH").all() and len(out) == 5                                # and no duplicate (class 8) rows
    assert (expr.match(p, p, pairs, log_a=False, log_b=False, individual=individual, pcs=0).call != "MATCH").all()


def test_pcs_option_reaches_the_matching(tmp_path, monkeypatch):
    cli.main(["simulate", "--outdir", str(tmp_path)])
    seen = spy_pcs(monkeypatch)
    args = ["expr-match", "--samplesheet", str(tmp_path / "samplesheet.csv"), "--matrix-a", str(tmp_path / "rna_counts.tsv"), "--matrix-b",
            str(tmp_path / "protein_log2.tsv"), "--modality-a", "rna", "--modality-b", "protein", "--log-a", "--out", str(tmp_path / "rp.tsv")]
    cli.main(args)
    cli.main(args + ["--pcs", "3"])
    assert seen == [0, 0, 3, 3]      # 24 and 28 files: none by default
