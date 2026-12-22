"""DNA-protein identity through the command line (prepare -> cv -> fit -> score, the steps of the pipeline option
--dnaprot_fit) and the rules that set and apply the cuts."""
import gzip
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from spiritqc import cli, dnaprot, simulate

DATA = Path(__file__).resolve().parents[1] / "data" / "dnaprot_fit"  # the inputs of tests/dnaprot_fit.nf.test


# ------------------------------------------------------------------ dnaprot-prepare
def _small_inputs(d: Path) -> list[str]:
    """Three DNA samples, four VCF sites (one outside the site table), two genes; returns the required arguments."""
    with gzip.open(d / "dna.vcf.gz", "wt") as f:
        f.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tD1\tD2\tD3\n")
        f.write("chr1\t100\t.\tA\tG\t.\t.\t.\tGT\t0/1\t1/1\t0/0\n")
        f.write("chr1\t150\t.\tA\tG\t.\t.\t.\tGT\t1/1\t1/1\t1/1\n")           # not in the site table: skipped
        f.write("chr1\t200\t.\tA\tG\t.\t.\t.\tGT:DP\t./.:0\t0|1:9\t1|1:8\n")  # missing, phased, extra FORMAT field
        f.write("chr2\t300\t.\tA\tG\t.\t.\t.\tGT\t0/0\t1|0\t./.\n")
    # chromosome names with and without 'chr'; the last site is absent from the VCF and is dropped
    (d / "site_gene.tsv").write_text("chrom\tpos\tgene\nchr1\t100\tGA\n1\t200\tGA\nchr2\t300\tGB\nchr2\t999\tGC\n")
    (d / "gene_z.tsv").write_text("gene\tP1\tP2\tP3\nGA\t0.5\t-1.0\t2.0\nGB\t0.1\t0.2\t0.3\n")  # genes x proteomes
    (d / "peptide_z.tsv").write_text("proteome\tgene\tpeptide\tz\nP1\tGA\tPEPK\t1.5\nP2\tGA\tPEPK\t-0.5\nP3\tGB\tAAAR\t0.7\n")
    (d / "lof.tsv").write_text("dna\tgene\thom\nD2\tGB\t1\n")
    (d / "persons.tsv").write_text("dna\tproteome\tplex\nD1\tP1\tplex1\nD2\tP2\tplex1\nD3\tP3\tplex2\n")
    (d / "proteomes.tsv").write_text("proteome\tplex\tproteins_quantified\tqc_pass\nP1\tplex1\t8000\tTrue\nP2\tplex1\t3000\tTrue\nP3\tplex2\t8000\tFalse\n")
    return ["dnaprot-prepare", "--vcf", str(d / "dna.vcf.gz"), "--site-gene", str(d / "site_gene.tsv"), "--gene-z", str(d / "gene_z.tsv"),
            "--persons", str(d / "persons.tsv"), "--proteomes", str(d / "proteomes.tsv")]


def test_prepare_from_a_vcf_and_tables(tmp_path):
    args = _small_inputs(tmp_path)
    cli.main(args + ["--peptide-z", str(tmp_path / "peptide_z.tsv"), "--lof", str(tmp_path / "lof.tsv"), "--out", str(tmp_path / "prep")])
    P = dnaprot.Prepared(str(tmp_path / "prep"))
    assert P.samples == ["D1", "D2", "D3"]
    assert np.asarray(P.geno).tolist() == [[1, -1, 0], [2, 1, 1], [0, 2, -1]]  # samples x kept sites, -1 = missing
    assert np.isnan(P.dosage(["D3", "D1"])).tolist() == [[False, False, True], [False, True, False]]
    assert P.cand["A_gene"].values.tolist() == [[0, "GA"], [1, "GA"], [2, "GB"]]  # site = column of the matrix
    assert P.Zg.index.tolist() == ["P1", "P2", "P3"] and P.Zg.at["P2", "GA"] == -1.0  # proteomes x genes inside
    assert P.Zp.columns.tolist() == ["GA|PEPK", "GB|AAAR"] and P.Zp.at["P3", "GB|AAAR"] == 0.7 and np.isnan(P.Zp.at["P3", "GA|PEPK"])
    assert sorted(map(tuple, P.cand["C_peptide"].values.tolist())) == [(0, "GA|PEPK"), (1, "GA|PEPK"), (2, "GB|AAAR")]
    assert list(P.lofmap) == ["D2"] and P.lofmap["D2"].values.tolist() == [["GB", 1]]
    assert P.persons.proteome.tolist() == ["P1", "P2", "P3"] and P.proteomes.qc_pass.tolist() == [True, True, False]


def test_prepare_without_the_optional_tables(tmp_path):
    cli.main(_small_inputs(tmp_path) + ["--out", str(tmp_path / "prep")])
    assert not (tmp_path / "prep" / "peptide_z.parquet").exists() and not (tmp_path / "prep" / "lof.tsv").exists()
    P = dnaprot.Prepared(str(tmp_path / "prep"))
    assert P.Zp.shape == (3, 0) and P.cand["C_peptide"].empty and P.lofmap == {}


def test_testable_needs_loci_qc_and_proteins(tmp_path):
    cli.main(_small_inputs(tmp_path) + ["--out", str(tmp_path / "prep")])
    P = dnaprot.Prepared(str(tmp_path / "prep"))
    pair = lambda prot, n=dnaprot.MIN_LOCI: SimpleNamespace(prot=prot, A_gene_n=n)  # prot = row of the persons table
    fn = cli._testable_fn(P, None)
    assert fn(pair(0)) and fn(pair(1)) and not fn(pair(0, dnaprot.MIN_LOCI - 1))  # too few informative loci
    assert not fn(pair(2))                                                         # P3 failed QC
    fn = cli._testable_fn(P, 3001)
    assert fn(pair(0)) and not fn(pair(1))                                         # P2 has 3000 proteins
    assert cli._testable_fn(P, 3000)(pair(1))
    P.proteomes = P.proteomes.iloc[1:]
    assert not cli._testable_fn(P, None)(pair(0))                                  # a proteome without a QC record


# ------------------------------------------------------------------ prepare -> cv -> fit -> score
def test_committed_pipeline_inputs_are_the_writer_output(tmp_path):
    simulate.write_dnaprot_inputs(str(tmp_path))
    names = sorted(p.name for p in tmp_path.iterdir())
    assert names == sorted(p.name for p in DATA.iterdir())
    read = lambda f: gzip.decompress(f.read_bytes()) if f.name.endswith(".gz") else f.read_bytes()
    for n in names:
        assert read(DATA / n) == read(tmp_path / n), n
    assert sum(p.stat().st_size for p in DATA.iterdir()) < 1_000_000


@pytest.fixture(scope="module")
def fitted(tmp_path_factory):
    """The three fitting steps as the subworkflow runs them, on the inputs of the nf-test."""
    d = tmp_path_factory.mktemp("dnaprot_fit")
    cli.main(["dnaprot-prepare", "--vcf", str(DATA / "dna.vcf.gz"), "--site-gene", str(DATA / "site_gene.tsv"), "--gene-z", str(DATA / "gene_z.tsv"),
              "--lof", str(DATA / "lof.tsv"), "--persons", str(DATA / "persons.tsv"), "--proteomes", str(DATA / "proteomes.tsv"), "--out", str(d / "prepared")])
    cli.main(["dnaprot-cv", "--prepared", str(d / "prepared"), "--out", str(d / "cv")])
    cli.main(["dnaprot-fit", "--prepared", str(d / "prepared"), "--cv", str(d / "cv" / "pair_scores.parquet"),
              "--thresholds", str(d / "cv" / "thresholds.json"), "--out", str(d / "model")])
    return d


def test_cv_writes_scores_tables_and_cuts(fitted):
    S = pd.read_parquet(fitted / "cv" / "pair_scores.parquet")
    assert sorted(S.seed.unique()) == list(dnaprot.SEEDS) and S.groupby("seed").same.sum().eq(78).all()  # every person held out once per seed
    assert pd.read_csv(fitted / "cv" / "routes_summary.csv", index_col=0).at["A_gene", "auc"] > 0.95
    th = json.loads((fitted / "cv" / "thresholds.json").read_text())
    assert set(th) == {"T_match", "T_mismatch", "margin", "safety_raised"} and th["margin"] == dnaprot.MARGINS[0]
    t = pd.read_csv(fitted / "cv" / "three_way_cv_heldout.csv")
    assert t.margin.tolist() == list(dnaprot.MARGINS) and (t.testable_share_correct == 1).all()
    first = t.iloc[0]  # the primary margin
    assert first.P_match_given_correct > 0.9 and first.P_mismatch_given_wrong > 0.9
    assert first.P_match_given_wrong == 0 and first.P_mismatch_given_correct == 0 and th["safety_raised"] is False


def test_fit_takes_the_cuts_of_the_cross_validation(fitted, tmp_path):
    th = json.loads((fitted / "cv" / "thresholds.json").read_text())
    spec, routes = dnaprot.load_model(str(fitted / "model"))
    assert {k: spec[k] for k in ("T_match", "T_mismatch", "margin")} == {k: th[k] for k in ("T_match", "T_mismatch", "margin")}
    assert spec["persons"] == 78 and spec["features"] == dnaprot.FEATURES and len(spec["coef"]) == len(dnaprot.FEATURES)
    assert spec["routes"]["A_gene"] == len(routes["A_gene"]) > dnaprot.MIN_LOCI
    # without --thresholds the model keeps the cuts of dnaprot.fit: the same quantiles while the safety rule has not fired
    cli.main(["dnaprot-fit", "--prepared", str(fitted / "prepared"), "--cv", str(fitted / "cv" / "pair_scores.parquet"), "--out", str(tmp_path / "m")])
    own = json.loads((tmp_path / "m" / "model.json").read_text())
    assert own["T_match"] == pytest.approx(th["T_match"]) and own["T_mismatch"] == pytest.approx(th["T_mismatch"])
    assert own["coef"] == spec["coef"]
    # any other cuts given with --thresholds replace them
    (tmp_path / "th.json").write_text(json.dumps({"T_match": 1.25, "T_mismatch": -3.5, "margin": 2.5, "safety_raised": True}))
    cli.main(["dnaprot-fit", "--prepared", str(fitted / "prepared"), "--cv", str(fitted / "cv" / "pair_scores.parquet"),
              "--thresholds", str(tmp_path / "th.json"), "--out", str(tmp_path / "m2")])
    given = json.loads((tmp_path / "m2" / "model.json").read_text())
    assert (given["T_match"], given["T_mismatch"], given["margin"]) == (1.25, -3.5, 2.5) and given["coef"] == spec["coef"]


def test_cv_min_proteins_reaches_the_heldout_check(fitted, tmp_path, monkeypatch):
    """The pair scores of the fixture again (no second cross-validation); no synthetic proteome has 9000 proteins."""
    monkeypatch.setattr(dnaprot, "cv_pairs", lambda P: pd.read_parquet(fitted / "cv" / "pair_scores.parquet"))
    cli.main(["dnaprot-cv", "--prepared", str(fitted / "prepared"), "--min-proteins", "9000", "--out", str(tmp_path / "cv")])
    t = pd.read_csv(tmp_path / "cv" / "three_way_cv_heldout.csv")
    assert (t.testable_share_correct == 0).all() and (t.P_match_given_correct == 0).all() and (t.P_mismatch_given_wrong == 0).all()
    assert json.loads((tmp_path / "cv" / "thresholds.json").read_text()) == json.loads((fitted / "cv" / "thresholds.json").read_text())


def test_score_finds_the_swap_and_only_the_swap(fitted, tmp_path):
    """What tests/dnaprot_fit.nf.test asserts on the pipeline output, here through the same commands."""
    cli.main(["dnaprot-score", "--prepared", str(fitted / "prepared"), "--model", str(fitted / "model"),
              "--samplesheet", str(DATA / "samplesheet.csv"), "--out", str(tmp_path / "dnaprot.parquet")])
    assert len(pd.read_parquet(tmp_path / "dnaprot.parquet")) == 80 * 80  # every DNA against every proteome
    calls = pd.read_csv(tmp_path / "dnaprot.calls.tsv", sep="\t")
    pairs = pd.read_csv(tmp_path / "dnaprot.pairs.tsv", sep="\t")
    assert len(calls) == len(pairs) == 80 and calls.testable.all()
    mism = pairs[pairs.call == "MISMATCH"]
    assert set(zip(mism.sample_a, mism.sample_b)) == {("D000", "P001"), ("D001", "P000")} and (mism.conflict == 10).all()
    assert (pairs.call[pairs.call != "MISMATCH"] == "MATCH").all()  # D000 and D001 were not among the persons of the fit
    cli.main(["verdict", "--samplesheet", str(DATA / "samplesheet.csv"), "--pairs", str(tmp_path / "dnaprot.pairs.tsv"), "--prefix", str(tmp_path / "spirit")])
    v = pd.read_csv(tmp_path / "spirit.samples.tsv", sep="\t")
    assert set(v.loc[v.status == "fail", "sample"]) == {"D000", "D001", "P000", "P001"} and (v.status == "pass").sum() == 156


def test_score_a_dna_list_against_annotated_pairs(fitted, tmp_path):
    (tmp_path / "dna.txt").write_text("D002\nD003\nD004\nD005\n")
    (tmp_path / "pairs.tsv").write_text("dna_sample\tproteome\nD002\tP002\nD003\tP003\nD004\tP_UNKNOWN\nD070\tP070\n")
    args = ["dnaprot-score", "--prepared", str(fitted / "prepared"), "--model", str(fitted / "model"), "--dna", str(tmp_path / "dna.txt"),
            "--annotated", str(tmp_path / "pairs.tsv")]
    cli.main(args + ["--out", str(tmp_path / "s.parquet")])
    O = pd.read_parquet(tmp_path / "s.parquet")
    assert sorted(O.dna_sample.unique()) == ["D002", "D003", "D004", "D005"] and len(O) == 4 * 80
    pairs = pd.read_csv(tmp_path / "s.pairs.tsv", sep="\t").set_index("sample_a")
    # a proteome that is not in the prepared input and a DNA that was not scored cannot be tested
    assert pairs.call.to_dict() == {"D002": "MATCH", "D003": "MATCH", "D004": "NOT_TESTABLE", "D070": "NOT_TESTABLE"}
    assert pairs.conflict.isna().all()
    cli.main(args + ["--min-proteins", "9000", "--out", str(tmp_path / "t.parquet")])  # the synthetic proteomes have 8000
    assert (pd.read_csv(tmp_path / "t.pairs.tsv", sep="\t").call == "NOT_TESTABLE").all()


def test_score_without_recorded_pairs_writes_the_scores_only(fitted, tmp_path):
    cli.main(["dnaprot-score", "--prepared", str(fitted / "prepared"), "--model", str(fitted / "model"), "--out", str(tmp_path / "s.parquet")])
    assert [p.name for p in tmp_path.iterdir()] == ["s.parquet"]


# ------------------------------------------------------------------ the safety rule of the cuts
def _planted_scores(n_folds: int, high_wrong: int) -> pd.DataFrame:
    """Pair scores of n_folds folds of two persons: the own proteome scores 5, the other one -5. For the first
    `high_wrong` persons (all in fold 0) the other proteome scores 9, 10, ...: a held-out wrong label that looks right."""
    rows = []
    for k in range(n_folds):
        for d in (2 * k, 2 * k + 1):
            for p in (2 * k, 2 * k + 1):
                rows.append({"dna": d, "prot": p, "fold": k, "same": int(d == p), "p": 5.0 if d == p else 9.0 + d if d < high_wrong else -5.0})
    zero = {c: 0.0 for c in dnaprot.COMBINED}
    return pd.DataFrame(rows).assign(seed=46, same_plex=1, A_gene_n=100, **zero)


@pytest.mark.parametrize("n_folds, high_wrong, raised", [(10, 0, False), (100, 1, False), (100, 2, True)])
def test_safety_rule_raises_t_match(monkeypatch, n_folds, high_wrong, raised):
    """Of 200 held-out wrong labels, one called MATCH is exactly 0.5 % (the cuts stay), two are 1 % (T_match is raised to
    the 99.99th percentile of the different-person scores). The second-level score is replaced by the planted one."""
    monkeypatch.setattr(dnaprot, "oof_scores", lambda S, cols, seed: S.p.to_numpy())
    S = _planted_scores(n_folds, high_wrong)
    table, cut = dnaprot.heldout_three_way(S, lambda pair: True)
    diff = S.p[S.same == 0]
    assert table.margin.tolist() == list(dnaprot.MARGINS)
    assert table.P_match_given_wrong[0] == high_wrong / (2 * n_folds) and table.testable_share_correct[0] == 1
    assert cut["safety_raised"] is raised and cut["margin"] == 2.0 and cut["T_mismatch"] == 5.0  # 1st percentile of the same-person scores
    assert cut["T_match"] == pytest.approx(np.quantile(diff, 0.9999 if raised else 0.999))
    if raised:
        assert cut["T_match"] > np.quantile(diff, 0.999)
    if not high_wrong:  # clean scores: every correct label MATCH, every wrong label MISMATCH, at every margin
        assert (table.P_match_given_correct == 1).all() and (table.P_mismatch_given_wrong == 1).all() and cut["T_match"] == -5.0


def test_safety_rule_counts_testable_pairs_only(monkeypatch):
    monkeypatch.setattr(dnaprot, "oof_scores", lambda S, cols, seed: S.p.to_numpy())
    table, cut = dnaprot.heldout_three_way(_planted_scores(10, 2), lambda pair: False)  # 2 of 20 wrong labels would be MATCH
    assert (table[["P_match_given_correct", "P_match_given_wrong", "P_mismatch_given_wrong", "testable_share_correct"]] == 0).all().all()
    assert (table.ambiguous_correct == 1).all() and cut["safety_raised"] is False


# ------------------------------------------------------------------ the three-way call and the pair table
def test_decide_edges():
    tm, tmm, margin = 2.0, -1.0, 2.0
    call = lambda s_a, s_o, testable=True: dnaprot.decide([s_a], [s_o], [testable], tm, tmm, margin)[0]
    assert call(2.0, 0.0) == "MATCH"                 # at T_match and exactly the margin
    assert call(1.999, -5.0) == "AMBIGUOUS"          # just below T_match
    assert call(5.0, 3.001) == "AMBIGUOUS"           # the best other proteome is within the margin
    assert call(-1.001, 2.0) == "MISMATCH"           # below T_mismatch, another proteome at T_match
    assert call(-1.0, 2.0) == "AMBIGUOUS"            # T_mismatch itself is not below it
    assert call(-1.001, 1.999) == "AMBIGUOUS"        # no other proteome reaches T_match
    assert call(-9.0, -8.0) == "AMBIGUOUS"           # low everywhere (a poor proteome): not a mismatch
    assert call(5.0, np.nan) == "AMBIGUOUS"          # no other proteome to compare with
    assert call(np.nan, 5.0) == "AMBIGUOUS"          # the recorded pair was not scored
    assert call(5.0, 0.0, False) == "AMBIGUOUS" and call(-5.0, 5.0, False) == "AMBIGUOUS"  # not testable: never called
    assert dnaprot.decide([], [], [], tm, tmm, margin).tolist() == []
    # cuts that cross (T_mismatch above T_match): the margin keeps the two calls apart
    assert dnaprot.decide([3.0, 3.0], [0.0, 6.0], [True, True], 2.0, 4.0, 2.0).tolist() == ["MATCH", "MISMATCH"]


def test_to_pairs_marks_untestable_pairs():
    calls = pd.DataFrame({"dna_sample": ["D1", "D2", "D3", "D4"], "proteome": ["P1", "P2", "P3", "P4"], "score": [4.1234, -5.0, np.nan, -5.0],
                          "score_best_other": [0.0, 4.0, 1.0, 4.0], "A_gene_n": [80, 80, np.nan, 10],
                          "testable": [True, True, False, False], "call": ["MATCH", "MISMATCH", "AMBIGUOUS", "MISMATCH"]})
    pairs = dnaprot.to_pairs(calls)
    assert pairs.columns.tolist() == ["sample_a", "sample_b", "pair_type", "expected", "score", "n_sites", "call", "conflict"]
    assert pairs.call.tolist() == ["MATCH", "MISMATCH", "NOT_TESTABLE", "NOT_TESTABLE"]  # whatever the call column said
    assert pairs.conflict.fillna(0).tolist() == [0, 10, 0, 0]                           # only a testable MISMATCH is a conflict
    assert (pairs.pair_type == "DNA-PROTEIN").all() and (pairs.expected == "same").all() and pairs.score[0] == 4.123
    assert calls.call.tolist() == ["MATCH", "MISMATCH", "AMBIGUOUS", "MISMATCH"]         # the input is left as it was
