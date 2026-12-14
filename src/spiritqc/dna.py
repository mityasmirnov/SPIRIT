"""Genotype-based checks from somalier output: identity of expected pairs, relatedness against the pedigree, DNA sex and
ancestry, reported as calls and as the six conflict classes of docs/DESIGN.md.

somalier works on any alignment or VCF, so the same rules cover DNA-DNA, DNA-RNA, RNA-RNA and array-DNA pairs; the
thresholds can differ per pair type because RNA covers fewer sites.
"""
from __future__ import annotations

import pandas as pd

CONFLICTS = {
    1: "same individual, different genotype",
    2: "different individuals, same genotype",
    3: "recorded parent and child not first-degree",
    4: "first-degree relatives across families",
    5: "molecular sex differs from recorded sex",
    6: "genetic ancestry differs from record",
    7: "molecular sex differs between modalities",
}
SAME, FIRST = 0.8, 0.35  # relatedness: identical ~1, first-degree ~0.5, second-degree ~0.25


def _read(path: str) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t", dtype=str)
    df.columns = [c.lstrip("#") for c in df.columns]
    return df


def observed(rel: float) -> str:
    return "same" if rel >= SAME else "first-degree" if rel >= FIRST else "second-degree" if rel >= 0.17 else "unrelated"


def pair_calls(pairs: pd.DataFrame, sheet: pd.DataFrame, min_sites: int = 300, mismatch_below: float = 0.5) -> pd.DataFrame:
    """One row per expected same-individual pair, per recorded parent-child pair, and per unexpected close pair."""
    s = sheet.set_index("sample")
    for c in ("relatedness", "ibs0", "n"):
        pairs[c] = pd.to_numeric(pairs[c])
    parents = {(r.father, r.individual) for r in sheet.itertuples() if r.father} | \
              {(r.mother, r.individual) for r in sheet.itertuples() if r.mother}
    rows = []
    for p in pairs.itertuples():
        a, b = p.sample_a, p.sample_b
        if a not in s.index or b not in s.index:
            continue
        ia, ib = s.at[a, "individual"], s.at[b, "individual"]
        pair_type = "-".join(sorted([s.at[a, "modality"].upper(), s.at[b, "modality"].upper()]))
        base = {"sample_a": a, "sample_b": b, "pair_type": pair_type, "relatedness": p.relatedness, "ibs0": p.ibs0,
                "n_sites": p.n, "observed": observed(p.relatedness)}
        if p.n < min_sites:
            expected = "same" if ia == ib else None
            if expected:
                rows.append({**base, "expected": expected, "call": "NOT_TESTABLE", "conflict": None})
            continue
        if ia == ib:
            call = "MATCH" if p.relatedness >= SAME else "MISMATCH" if p.relatedness < mismatch_below else "AMBIGUOUS"
            rows.append({**base, "expected": "same", "call": call, "conflict": 1 if call == "MISMATCH" else None})
        elif p.relatedness >= SAME:
            rows.append({**base, "expected": "different", "call": "MISMATCH", "conflict": 2})
        elif (ia, ib) in parents or (ib, ia) in parents:
            ok = FIRST <= p.relatedness < SAME
            rows.append({**base, "expected": "parent-child", "call": "MATCH" if ok else "MISMATCH",
                         "conflict": None if ok else 3})
        elif p.relatedness >= FIRST and s.at[a, "family"] != s.at[b, "family"]:
            rows.append({**base, "expected": "unrelated", "call": "MISMATCH", "conflict": 4})
    cols = ["sample_a", "sample_b", "pair_type", "expected", "observed", "relatedness", "ibs0", "n_sites", "call", "conflict"]
    return pd.DataFrame(rows, columns=cols)


def dna_sex(samples: pd.DataFrame) -> pd.DataFrame:
    """Sex from X heterozygosity relative to the autosomes and, where depth exists, Y depth relative to autosomes."""
    d = samples.copy()
    num = ["n_het", "n_hom_ref", "n_hom_alt", "X_het", "X_n", "Y_depth_mean", "depth_mean"]
    d[num] = d[num].apply(pd.to_numeric, errors="coerce")
    auto_het = d.n_het / (d.n_het + d.n_hom_ref + d.n_hom_alt)
    x_het = (d.X_het / d.X_n) / auto_het
    y = d.Y_depth_mean / d.depth_mean
    has_y = (d.depth_mean > 0) & y.notna()
    male = (x_het < 0.2) & (~has_y | (y > 0.2))
    female = (x_het > 0.5) & (~has_y | (y < 0.1))
    sex = pd.Series("unknown", index=d.index).mask(male, "male").mask(female, "female")
    contamination = pd.to_numeric(d.get("contamination_charr"), errors="coerce")  # somalier >= 0.3.7 (CHARR)
    return pd.DataFrame({"sample": d.sample_id, "x_het_ratio": x_het, "y_depth_ratio": y.where(has_y),
                         "sex_predicted": sex, "contamination": contamination})


def sex_conflicts(pred: pd.DataFrame, sheet: pd.DataFrame) -> pd.DataFrame:
    m = pred.merge(sheet[["sample", "sex"]].rename(columns={"sex": "sex_recorded"}), on="sample")
    rec = m.sex_recorded.str.lower().fillna("")
    known = rec.isin(["male", "female"]) & m.sex_predicted.isin(["male", "female"])
    m["conflict"] = (known & (rec != m.sex_predicted)).map({True: 5, False: None})
    return m


def ancestry_conflicts(anc: pd.DataFrame, sheet: pd.DataFrame) -> pd.DataFrame:
    """somalier ancestry output vs an optional 'ancestry' column (super-population label) in the sample sheet."""
    anc = anc.rename(columns={"sample_id": "sample"})[["sample", "predicted_ancestry"]]
    if "ancestry" not in sheet:
        return anc.assign(ancestry_recorded=None, conflict=None)
    m = anc.merge(sheet[["sample", "ancestry"]].rename(columns={"ancestry": "ancestry_recorded"}), on="sample")
    known = m.ancestry_recorded.fillna("").ne("")
    m["conflict"] = (known & (m.ancestry_recorded != m.predicted_ancestry)).map({True: 6, False: None})
    return m


def run(pairs_tsv: str, samples_tsv: str, sheet: pd.DataFrame, ancestry_tsv: str | None = None,
        min_sites: int = 300) -> dict[str, pd.DataFrame]:
    out = {"pairs": pair_calls(_read(pairs_tsv), sheet, min_sites),
           # X heterozygosity is a DNA signal; RNA shows skewed X inactivation, so RNA sex comes from expression
           "sex": sex_conflicts(dna_sex(_read(samples_tsv)), sheet[sheet.modality.isin(["dna", "array"])])}
    if ancestry_tsv:
        out["ancestry"] = ancestry_conflicts(_read(ancestry_tsv), sheet)
    return out
