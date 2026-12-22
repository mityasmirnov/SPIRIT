"""DNA-protein identity: do a DNA sample and a proteome come from the same person?

Common genetic variants change the level of the protein of the gene they sit in (cis effects). Learn those effects on
persons whose DNA and proteome are known to belong together, then score every DNA against every proteome: a proteome
that fits the DNA's genotypes through the learnt effects scores high.

Routes (each learnt inside the training folds, a person's DNA and proteome never split):
  A  gene level: variant inside a gene -> that gene's protein z, linear in the alternative-allele dosage;
  C  peptide level: variant inside a gene -> the z of each detected peptide of that gene (a missense variant can remove
     the reference peptide);
  B  rare loss alleles (truncating / splice-site) -> low z of that gene's protein.
Route score of a pair = sum over the selected associations of log N(z | a + b d, s) - log N(z | mu, sd).
A second-level logistic regression combines the standardised route scores; thresholds come from the cross-validated
scores; the three-way call is MATCH / MISMATCH / AMBIGUOUS from the recorded pair against the best other proteome.

Input is a prepared directory (see `prepare` and docs/usage.md): geno.npy, samples.txt, site_gene.tsv, gene_z.parquet,
peptide_z.parquet (optional), lof.tsv (optional), persons.tsv, proteomes.tsv.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

from . import InputError

SEEDS = (46, 47, 48)
MIN_ABS_T = 4.0   # an association is kept if |t| >= 4 in the training persons
MAX_ASSOC = 3000  # at most this many associations per route (largest |t|)
MIN_LOCI = 50     # a DNA-proteome pair is testable with at least this many informative route-A loci
FEATURES = ["A_gene_llr_zd", "A_gene_llr_zp", "C_peptide_llr_zd", "C_peptide_llr_zp", "B_lof_negz_hom", "B_lof_negz_het"]
COMBINED = ["A_gene_llr", "C_peptide_llr", "B_lof_negz_hom", "B_lof_negz_het"]  # route scores before standardising
MARGINS = (2.0, 1.0, 3.0)  # the first is the primary margin


# ------------------------------------------------------------------ prepared input
class Prepared:
    """The prepared directory, read once."""

    def __init__(self, d: str):
        d = Path(d)
        self.dir = d
        self.samples = [s.strip() for s in (d / "samples.txt").read_text().split("\n") if s.strip()]
        self.geno = np.load(d / "geno.npy", mmap_mode="r")  # int8, samples x sites, -1 = missing
        sg = pd.read_csv(d / "site_gene.tsv", sep="\t", dtype={"gene": str})
        self.Zg = pd.read_parquet(d / "gene_z.parquet")
        self.Zp = pd.read_parquet(d / "peptide_z.parquet") if (d / "peptide_z.parquet").exists() else pd.DataFrame(index=self.Zg.index)
        self.persons = pd.read_csv(d / "persons.tsv", sep="\t", dtype=str)
        self.proteomes = pd.read_csv(d / "proteomes.tsv", sep="\t", dtype={"proteome": str, "plex": str})
        sg = sg.drop_duplicates()
        pep_gene = pd.Series({c: c.split("|", 1)[0] for c in self.Zp.columns})
        candC = sg.merge(pep_gene.rename("gene").reset_index().rename(columns={"index": "feat"}), on="gene")[["site", "feat"]]
        self.cand = {"A_gene": sg.rename(columns={"gene": "feat"}), "C_peptide": candC}
        lof = pd.read_csv(d / "lof.tsv", sep="\t", dtype={"dna": str, "gene": str}) if (d / "lof.tsv").exists() else pd.DataFrame(columns=["dna", "gene", "hom"])
        self.lofmap = {k: g[["gene", "hom"]] for k, g in lof.groupby("dna")}
        genes = sorted(set(lof.gene))
        self.Zall = self.Zg.reindex(columns=genes) if genes else pd.DataFrame(index=self.Zg.index)
        self.col = {s: i for i, s in enumerate(self.samples)}

    def dosage(self, dna: list[str]) -> np.ndarray:
        """Samples x sites float32 with NaN for missing (the layout the routes expect)."""
        g = np.asarray(self.geno[[self.col[s] for s in dna]]).astype(np.float32)
        g[g < 0] = np.nan
        return g


def prepare(out: str, *, geno: np.ndarray, samples: list[str], site_gene: pd.DataFrame, gene_z: pd.DataFrame,
            peptide_z: pd.DataFrame | None, lof: pd.DataFrame | None, persons: pd.DataFrame, proteomes: pd.DataFrame) -> None:
    """Write a prepared directory. geno: int8 samples x sites (-1 missing); site_gene: site (column index), gene;
    gene_z / peptide_z: proteome x gene or 'gene|peptide'; lof: dna, gene, hom; persons: dna, proteome, plex (confirmed
    same-person pairs, in a fixed order); proteomes: proteome, plex, proteins_quantified, qc_pass."""
    o = Path(out)
    o.mkdir(parents=True, exist_ok=True)
    np.save(o / "geno.npy", geno.astype(np.int8))
    (o / "samples.txt").write_text("\n".join(samples) + "\n")
    site_gene.to_csv(o / "site_gene.tsv", sep="\t", index=False)
    gene_z.to_parquet(o / "gene_z.parquet")
    if peptide_z is not None:
        peptide_z.to_parquet(o / "peptide_z.parquet")
    if lof is not None and len(lof):
        lof.to_csv(o / "lof.tsv", sep="\t", index=False)
    persons.to_csv(o / "persons.tsv", sep="\t", index=False)
    proteomes.to_csv(o / "proteomes.tsv", sep="\t", index=False)


# ------------------------------------------------------------------ routes A / C / B
def assoc(D: np.ndarray, Z: np.ndarray, si: np.ndarray, fi: np.ndarray, feats: np.ndarray, chunk: int = 50_000) -> list:
    """Per (site, feature) pair: least squares of the feature z on the alt dosage over persons with both; kept if n >= 30,
    var(d) > 0 and |t| >= MIN_ABS_T. Vectorised in chunks of pairs."""
    kept = []
    for c0 in range(0, len(si), chunk):
        s_, f_ = si[c0:c0 + chunk], fi[c0:c0 + chunk]
        d, z = D[:, s_].astype(np.float64), Z[:, f_].astype(np.float64)
        m = ~np.isnan(d) & ~np.isnan(z)
        n = m.sum(0)
        d0, z0 = np.where(m, d, 0.0), np.where(m, z, 0.0)
        with np.errstate(invalid="ignore", divide="ignore"):
            dm, zm = d0.sum(0) / n, z0.sum(0) / n
            dc, zc = np.where(m, d - dm, 0.0), np.where(m, z - zm, 0.0)
            vd = (dc ** 2).sum(0)
            b = (dc * zc).sum(0) / vd
            a = zm - b * dm
            r = np.where(m, z - (a + b * d), 0.0)
            rss = (r ** 2).sum(0)
            se = np.sqrt(rss / (n - 2) / vd)
            t = np.abs(b / se)
            rsd = np.sqrt(rss / n - (r.sum(0) / n) ** 2)
            zsd = np.sqrt((zc ** 2).sum(0) / n)
        ok = (n >= 30) & (vd > 0) & (se > 0) & (t >= MIN_ABS_T)
        for k in np.flatnonzero(ok):
            kept.append((int(s_[k]), feats[c0 + k], a[k], b[k], max(rsd[k], 0.2), zm[k], max(zsd[k], 0.2), t[k]))
    return kept


def fit_routes(P: Prepared, Dtr: np.ndarray, prot_tr: list[str]) -> dict[str, pd.DataFrame]:
    """Associations of routes A and C learnt on the given persons (rows of Dtr = their DNA, prot_tr = their own proteomes)."""
    routes = {}
    for name, Z in (("A_gene", P.Zg), ("C_peptide", P.Zp)):
        cand = P.cand[name]
        Ztr = Z.reindex(prot_tr).to_numpy()
        col = {c: n_ for n_, c in enumerate(Z.columns)}
        cc = cand[cand.feat.isin(col)]
        kept = assoc(Dtr, Ztr, cc.site.to_numpy(), cc.feat.map(col).to_numpy(), cc.feat.to_numpy())
        routes[name] = pd.DataFrame(sorted(kept, key=lambda x: -x[-1])[:MAX_ASSOC], columns=["s", "f", "a", "b", "sres", "mu", "sd", "t"])
    return routes


def score_routes(P: Prepared, routes: dict[str, pd.DataFrame], Dq: np.ndarray, dna: list[str], prots: list[str]) -> pd.DataFrame:
    """Route scores of every DNA (rows of Dq) against every proteome in prots (all pairs, DNA-major order)."""
    nd, npr = len(Dq), len(prots)
    out = {"dna": np.repeat(np.arange(nd), npr), "prot": np.tile(np.arange(npr), nd)}
    for name, K in routes.items():
        Z = P.Zg if name == "A_gene" else P.Zp
        if K.empty:
            out[f"{name}_llr"], out[f"{name}_n"] = np.zeros(nd * npr), np.zeros(nd * npr, int)
            continue
        Dk = Dq[:, K.s.to_numpy()]
        Zk = Z.reindex(prots).reindex(columns=K.f.to_numpy()).to_numpy()
        pred = K.a.to_numpy() + K.b.to_numpy() * Dk
        ll1 = -0.5 * ((Zk[None, :, :] - pred[:, None, :]) / K.sres.to_numpy()) ** 2 - np.log(K.sres.to_numpy())
        ll0 = (-0.5 * ((Zk - K.mu.to_numpy()) / K.sd.to_numpy()) ** 2 - np.log(K.sd.to_numpy()))[None, :, :]
        m = ~np.isnan(Dk)[:, None, :] & ~np.isnan(Zk)[None, :, :]
        out[f"{name}_llr"] = np.where(m, ll1 - ll0, 0.0).sum(-1).ravel()
        out[f"{name}_n"] = m.sum(-1).ravel()
    zb = P.Zall.reindex(prots)
    zbn = zb.to_numpy()
    bh, bt, bn = [], [], []
    for d in dna:
        g = P.lofmap.get(d)
        cols = [] if g is None else [(zb.columns.get_loc(gk), h) for gk, h in zip(g.gene, g.hom) if gk in zb.columns]
        for jj in range(npr):
            zz = [(zbn[jj, c], h) for c, h in cols if not np.isnan(zbn[jj, c])]
            bh.append(-sum(z for z, h in zz if h))
            bt.append(-sum(z for z, h in zz if not h))
            bn.append(len(zz))
    out["B_lof_negz_hom"], out["B_lof_negz_het"], out["B_lof_n"] = np.array(bh, float), np.array(bt, float), np.array(bn)
    return pd.DataFrame(out)


# ------------------------------------------------------------------ second level
def standardise(S: pd.DataFrame) -> pd.DataFrame:
    """Route scores standardised within each DNA row and each proteome column of the matrix they were scored in (a CV test
    fold, or the whole scan)."""
    S = S.copy()
    for c in ("A_gene_llr", "C_peptide_llr"):
        g1 = S.groupby(["fold", "dna"])[c]
        S[c + "_zd"] = (S[c] - g1.transform("mean")) / g1.transform("std").replace(0, 1)
        g2 = S.groupby(["fold", "prot"])[c]
        S[c + "_zp"] = (S[c] - g2.transform("mean")) / g2.transform("std").replace(0, 1)
    return S


def oof_scores(S: pd.DataFrame, cols: list[str], seed: int) -> np.ndarray:
    """Second-level logistic regression, 5-fold CV grouped by DNA person; the decision score of every pair."""
    from sklearn.linear_model import LogisticRegression
    dn = S.dna.to_numpy()
    X, y, p = S[cols].fillna(0).to_numpy(), S.same.to_numpy(), np.zeros(len(S))
    ud = np.unique(dn)
    f2 = pd.Series(np.random.default_rng(seed).permutation(len(ud)) % 5, index=ud).reindex(dn).to_numpy()
    for k in range(5):
        p[f2 == k] = LogisticRegression(max_iter=2000, class_weight="balanced").fit(X[f2 != k], y[f2 != k]).decision_function(X[f2 == k])
    return p


def cv_pairs(P: Prepared, seeds=SEEDS, log=print) -> pd.DataFrame:
    """Cross-validated route scores: 5 folds of persons per seed; routes learnt on 4 folds, every test DNA against every
    test proteome of the fold. 'same' marks the person's own proteome."""
    pers = P.persons
    D = P.dosage(list(pers.dna))
    prot = list(pers.proteome)
    plex = pers.plex.to_numpy()
    n = len(pers)
    out = []
    for seed in seeds:
        fold = np.random.default_rng(seed).permutation(n) % 5
        for k in range(5):
            tr, te = np.where(fold != k)[0], np.where(fold == k)[0]
            routes = fit_routes(P, D[tr], [prot[i] for i in tr])
            O = score_routes(P, routes, D[te], [pers.dna.iloc[i] for i in te], [prot[i] for i in te])
            O["dna"], O["prot"] = te[O.dna.to_numpy()], te[O.prot.to_numpy()]
            O["seed"], O["fold"] = seed, k
            O["same"] = (O.dna == O.prot).astype(int)
            O["same_plex"] = (plex[O.dna] == plex[O.prot]).astype(int)
            out.append(O)
            log("seed", seed, "fold", k, {r: len(v) for r, v in routes.items()})
    return pd.concat(out, ignore_index=True)


def auc(y, p) -> float:
    """Area under the ROC curve (rank statistic)."""
    from sklearn.metrics import roc_auc_score
    return float(roc_auc_score(y, p))


def per_person(S: pd.DataFrame, cols: list[str] = COMBINED, shared: set | None = None, key: str | None = None) -> tuple[pd.DataFrame, float]:
    """Cross-fitted combined score per seed, then per DNA person: does the own proteome rank first within its plex, and
    the share of other proteomes scoring at or above the 5th percentile of the true pairs (false match at 95 %
    sensitivity). With `shared` (a set of person keys, key = a column of S naming each DNA's and proteome's person) only
    pairs between those persons are kept, so versions can be compared on the same candidates. Returns the per-person
    table averaged over seeds and the mean AUC over seeds."""
    rows, aucs = [], []
    for seed, Sx in S.groupby("seed"):
        Sx = Sx.reset_index(drop=True)
        Sx["p"] = oof_scores(Sx, cols, seed)
        if shared is not None:
            Sx = Sx[Sx[f"{key}_dna"].isin(shared) & Sx[f"{key}_prot"].isin(shared)]
        sp = Sx[Sx.same_plex == 1]
        top = sp.loc[sp.groupby("dna").p.idxmax()].set_index("dna").same
        thr = np.quantile(Sx.p[Sx.same == 1], 0.05)
        fm = Sx[Sx.same == 0].groupby("dna").p.apply(lambda v: float((v >= thr).mean()))
        rows.append(pd.DataFrame({"top1_plex": top, "fmr95": fm}))
        aucs.append(auc(Sx.same, Sx.p))
    return pd.concat(rows).groupby(level=0).mean(), float(np.mean(aucs))


def route_table(S: pd.DataFrame) -> pd.DataFrame:
    """Per route set: AUC, AUC within plex, top-1 over all test proteomes and within plex, false match at 95 % sensitivity
    (mean over seeds)."""
    sets = {"A_gene": ["A_gene_llr"], "C_peptide": ["C_peptide_llr"], "B_lof": ["B_lof_negz_hom", "B_lof_negz_het"],
            "A+C": ["A_gene_llr", "C_peptide_llr"], "A+B+C": COMBINED, "A+B+C standardised (exploratory)": FEATURES}
    rows = []
    for seed, Sx in S.groupby("seed"):
        Sx = standardise(Sx.reset_index(drop=True))
        for name, cols in sets.items():
            Sx["p"] = oof_scores(Sx, cols, seed)
            sp = Sx[Sx.same_plex == 1]
            thr = np.quantile(Sx.p[Sx.same == 1], 0.05)
            rows.append({"route": name, "auc": auc(Sx.same, Sx.p), "auc_same_plex": auc(sp.same, sp.p) if sp.same.nunique() == 2 else np.nan,
                         "top1_all_test": Sx.loc[Sx.groupby("dna").p.idxmax()].same.mean(),
                         "top1_same_plex": sp.loc[sp.groupby("dna").p.idxmax()].same.mean(),
                         "fmr_at_95sens": float((Sx.p[Sx.same == 0] >= thr).mean())})
    return pd.DataFrame(rows).groupby("route").mean().round(4)


# ------------------------------------------------------------------ thresholds and the three-way call
def cuts(same_scores, diff_scores) -> tuple[float, float]:
    """T_match: at most 0.1 % of different-person pairs at or above; T_mismatch: 1st percentile of the same-person pairs."""
    return float(np.quantile(np.sort(np.asarray(diff_scores)), 0.999)), float(np.quantile(np.asarray(same_scores), 0.01))


def decide(s_a, s_o, testable, t_match, t_mismatch, margin):
    """MATCH: the recorded proteome scores at least T_match and beats the best other proteome by the margin.
    MISMATCH: it scores below T_mismatch while another proteome scores at least T_match and beats it by the margin.
    Otherwise AMBIGUOUS. Pairs that are not testable are never called MATCH or MISMATCH."""
    s_a, s_o, testable = np.asarray(s_a, float), np.asarray(s_o, float), np.asarray(testable, bool)
    match = testable & (s_a >= t_match) & (s_a - s_o >= margin)
    mism = testable & (s_a < t_mismatch) & (s_o >= t_match) & (s_o - s_a >= margin)
    return np.where(match, "MATCH", np.where(mism, "MISMATCH", "AMBIGUOUS"))


def heldout_three_way(S: pd.DataFrame, testable_of, margins=MARGINS) -> tuple[pd.DataFrame, dict]:
    """Held-out check of the three-way call with simulated mislabels: per seed and fold the cuts come from the other four
    folds and are applied to the held-out fold, once with the recorded (correct) proteome and once with a random wrong one.
    testable_of: function of a pair row of S (columns prot, A_gene_n, ...) -> bool (False where the pair has too few loci
    or the proteome failed QC).
    Returns the table over margins and the final cuts (from all cross-validated pairs)."""
    rows, allp = [], []
    for seed, Sx in S.groupby("seed"):
        Sx = standardise(Sx.reset_index(drop=True))
        Sx["p"] = oof_scores(Sx, FEATURES, seed)
        allp.append(Sx[["same", "p"]])
        rng = np.random.default_rng(seed)
        for k, test in Sx.groupby("fold"):
            train = Sx[Sx.fold != k]
            tm, tmm = cuts(train.p[train.same == 1], train.p[train.same == 0])
            for d, g in test.groupby("dna"):
                own = g[g.same == 1].iloc[0]
                others = g[g.same == 0]
                wrong = others.iloc[rng.integers(0, len(others))]
                for label, ann in (("correct", own), ("wrong", wrong)):
                    rows.append({"annotation": label, "s_a": ann.p, "s_o": g[g.prot != ann.prot].p.max(), "t_match": tm, "t_mm": tmm,
                                 "testable": bool(testable_of(ann))})
    C = pd.DataFrame(rows)
    table = []
    for m in margins:
        C["call"] = [decide([a], [o], [t], tm, tmm, m)[0] for a, o, t, tm, tmm in zip(C.s_a, C.s_o, C.testable, C.t_match, C.t_mm)]
        ct = pd.crosstab(C.annotation, C.call, normalize="index").reindex(columns=["MATCH", "MISMATCH", "AMBIGUOUS"], fill_value=0)
        table.append({"margin": m, "P_match_given_correct": ct.loc["correct", "MATCH"], "P_match_given_wrong": ct.loc["wrong", "MATCH"],
                      "P_mismatch_given_wrong": ct.loc["wrong", "MISMATCH"], "P_mismatch_given_correct": ct.loc["correct", "MISMATCH"],
                      "ambiguous_correct": ct.loc["correct", "AMBIGUOUS"], "ambiguous_wrong": ct.loc["wrong", "AMBIGUOUS"],
                      "testable_share_correct": float(C[C.annotation == "correct"].testable.mean())})
    P_ = pd.concat(allp)
    t_match, t_mm = cuts(P_.p[P_.same == 1], P_.p[P_.same == 0])
    safety = False
    if table[0]["P_match_given_wrong"] > 0.005:  # safety: raise T_match until a wrong label is called MATCH at most 0.5 % of the time
        t_match, safety = float(np.quantile(np.sort(P_.p[P_.same == 0].to_numpy()), 0.9999)), True
    return pd.DataFrame(table).round(4), {"T_match": t_match, "T_mismatch": t_mm, "margin": margins[0], "safety_raised": safety}


# ------------------------------------------------------------------ fit and score
def fit(P: Prepared, cv: pd.DataFrame, out: str, min_loci: int = MIN_LOCI, margin: float = MARGINS[0]) -> dict:
    """Routes on all persons, the second-level logistic on the cross-validated pairs, final cuts. Writes a model
    directory (routes_*.parquet, model.json)."""
    from sklearn.linear_model import LogisticRegression
    o = Path(out)
    o.mkdir(parents=True, exist_ok=True)
    pers = P.persons
    routes = fit_routes(P, P.dosage(list(pers.dna)), list(pers.proteome))
    S = pd.concat([standardise(g.reset_index(drop=True)) for _, g in cv.groupby("seed")], ignore_index=True)
    lr = LogisticRegression(max_iter=2000, class_weight="balanced").fit(S[FEATURES].fillna(0), S.same)
    p = np.concatenate([oof_scores(g.reset_index(drop=True), FEATURES, seed) for seed, g in S.groupby("seed")])
    t_match, t_mm = cuts(p[S.same.to_numpy() == 1], p[S.same.to_numpy() == 0])
    for name, K in routes.items():
        K.to_parquet(o / f"routes_{name}.parquet")
    spec = {"features": FEATURES, "coef": lr.coef_[0].tolist(), "intercept": float(lr.intercept_[0]), "T_match": t_match, "T_mismatch": t_mm,
            "margin": margin, "min_loci": min_loci, "persons": int(len(pers)), "routes": {k: int(len(v)) for k, v in routes.items()}}
    (o / "model.json").write_text(json.dumps(spec, indent=1))
    return spec


def load_model(model_dir: str) -> tuple[dict, dict]:
    d = Path(model_dir)
    spec = json.loads((d / "model.json").read_text())
    return spec, {n: pd.read_parquet(d / f"routes_{n}.parquet") for n in ("A_gene", "C_peptide")}


def score(P: Prepared, model_dir: str, dna: list[str], proteomes: list[str], chunk: int = 40, log=print) -> pd.DataFrame:
    """Every DNA against every proteome: route scores, combined score, informative loci."""
    spec, routes = load_model(model_dir)
    parts = []
    for c0 in range(0, len(dna), chunk):
        names = dna[c0:c0 + chunk]
        O = score_routes(P, routes, P.dosage(names), names, proteomes)
        O["dna"] += c0
        parts.append(O)
        log("dna", c0 + len(names), "of", len(dna))
    O = standardise(pd.concat(parts, ignore_index=True).assign(fold=0))
    O["score"] = O[FEATURES].fillna(0).to_numpy() @ np.array(spec["coef"]) + spec["intercept"]
    O["dna_sample"] = np.array(dna)[O.dna]
    O["proteome"] = np.array(proteomes)[O.prot]
    return O.drop(columns=["dna", "prot", "fold"])


def call(O: pd.DataFrame, annotated: pd.DataFrame, proteomes: pd.DataFrame, model_dir: str, min_proteins: int | None = None,
         min_loci: int | None = None, margin: float | None = None) -> pd.DataFrame:
    """Three-way call of every recorded (annotated) DNA-proteome pair against the best other proteome of that DNA.
    annotated: dna_sample, proteome. proteomes: proteome, qc_pass, proteins_quantified. A pair is testable with at least
    min_loci informative route-A loci, a proteome that passed QC and, if min_proteins is given, that many quantified proteins.
    min_loci and margin: None = the values stored in the model (model.json)."""
    spec, _ = load_model(model_dir)
    min_loci = spec["min_loci"] if min_loci is None else min_loci
    margin = spec["margin"] if margin is None else margin
    q = proteomes.drop_duplicates("proteome").set_index("proteome")
    a = annotated.merge(O, on=["dna_sample", "proteome"], how="left")
    best_other = O.merge(annotated, on="dna_sample", suffixes=("", "_rec"))
    best_other = best_other[best_other.proteome != best_other.proteome_rec].groupby("dna_sample").score.max()
    a["score_best_other"] = a.dna_sample.map(best_other)
    ok = q.qc_pass.reindex(a.proteome).fillna(False).astype(bool).to_numpy().copy()
    if min_proteins is not None:
        ok &= (q.proteins_quantified.reindex(a.proteome).to_numpy() >= min_proteins)
    a["testable"] = (a.A_gene_n >= min_loci).to_numpy() & ok
    a["call"] = decide(a.score, a.score_best_other, a.testable, spec["T_match"], spec["T_mismatch"], margin)
    return a[["dna_sample", "proteome", "score", "score_best_other", "A_gene_n", "testable", "call"]]


# ------------------------------------------------------------------ VCF reader
_GT = {"0/0": 0, "0|0": 0, "0/1": 1, "1/0": 1, "0|1": 1, "1|0": 1, "1/1": 2, "1|1": 2}


def read_vcf_dosage(vcf: str, keep: set[tuple[str, int]]) -> tuple[np.ndarray, list[str], list[tuple[str, int]]]:
    """Alt-allele dosage (int8, -1 missing) of the biallelic sites in `keep` ((chrom without 'chr', pos)), samples x sites.
    Returns the matrix, the sample names and the sites in column order."""
    import gzip
    op = gzip.open if str(vcf).endswith(".gz") else open
    cols, sites, samples = [], [], []
    with op(vcf, "rt") as f:
        for line in f:
            if line.startswith("##"):
                continue
            t = line.rstrip("\n").split("\t")
            if line.startswith("#"):
                samples = t[9:]
                continue
            key = (t[0].replace("chr", ""), int(t[1]))
            if key not in keep:
                continue
            cols.append(np.fromiter((_GT.get(x[:3], -1) for x in t[9:]), np.int8, count=len(samples)))
            sites.append(key)
    if not samples or not cols:
        raise InputError(f"{vcf}: " + ("the VCF has no sample columns" if not samples else
                         f"none of the {len(keep)} requested sites is in the VCF (chromosome names are compared without 'chr')"))
    return np.stack(cols, axis=1), samples, sites


def to_pairs(calls: pd.DataFrame) -> pd.DataFrame:
    """The calls as a SPIRIT pair table (spirit.pairs.tsv layout): a pair that is not testable is NOT_TESTABLE, a MISMATCH is
    conflict class 10."""
    c = calls.copy()
    c["call"] = np.where(~c.testable.astype(bool), "NOT_TESTABLE", c.call)
    return pd.DataFrame({"sample_a": c.dna_sample, "sample_b": c.proteome, "pair_type": "DNA-PROTEIN", "expected": "same",
                         "score": c.score.round(3), "n_sites": c.A_gene_n, "call": c.call,
                         "conflict": np.where(c.call == "MISMATCH", 10, np.nan)})
