"""Genotype-based checks from somalier output: identity of expected pairs, relatedness against the pedigree, DNA sex and
ancestry, reported as calls and as the six conflict classes of docs/DESIGN.md.

somalier works on any alignment or VCF, so the same rules cover DNA-DNA, DNA-RNA, RNA-RNA and array-DNA pairs; the
thresholds can differ per pair type because RNA covers fewer sites.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

CONFLICTS = {
    1: "same individual, different genotype",
    2: "different individuals, same genotype",
    3: "recorded parent and child not first-degree",
    4: "first-degree relatives across families",
    5: "molecular sex differs from recorded sex",
    6: "genetic ancestry differs from record",
    7: "molecular sex differs between modalities",
    8: "possible duplicate expression profile (check)",
    9: "protein sex differs (low reliability)",
    10: "DNA and proteome do not match (genotype against protein effects)",
    12: "DNA-protein mismatch contradicts matching DNA-RNA and RNA-protein pairs (check)",
    11: "sex-chromosome pattern (possible XXY or X0): confirm by karyotype (check)",
}
SAME, FIRST = 0.8, 0.35  # relatedness: identical ~1, first-degree ~0.5, second-degree ~0.25
MISMATCH_BELOW = 0.5     # files of one individual with a relatedness below this are a MISMATCH (between this and SAME: AMBIGUOUS)
# DNA sex: X heterozygosity relative to the autosomes (about 0 in males, about 0.5-1 in females) and Y depth relative to the
# autosomes; the karyotype screen (karyotype.py) reads the same four cuts
X_HET_MALE_MAX, X_HET_FEMALE_MIN, Y_PRESENT_MIN, Y_ABSENT_MAX = 0.25, 0.35, 0.2, 0.1


def _read(path: str) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t", dtype=str)
    df.columns = [c.lstrip("#") for c in df.columns]
    return df


def ibs0_baseline(pairs: pd.DataFrame) -> float | None:
    """Median IBS0 per informative site among clearly unrelated pairs of this cohort (None if too few)."""
    u = pairs[pairs.relatedness < 0.1]
    return float((u.ibs0 / u.n).median()) if len(u) >= 50 else None


def observed(rel: float, ibs0_frac: float, base: float | None, same: float = SAME, first: float = FIRST) -> str:
    """Relationship from relatedness and IBS0 (sites where the two are opposite homozygotes).

    Relatedness alone is inflated by population structure and consanguinity. IBS0 separates the degrees: relative to
    unrelated pairs of the same cohort it is about 0 for parent and child, about 1/4 for full siblings and about 1/2
    for second-degree relatives. Without a baseline (small cohorts) relatedness alone is used."""
    if rel >= same:
        return "same"
    if rel >= first:
        if base is None:
            return "first-degree"
        if ibs0_frac <= 0.1 * base:
            return "parent-child"
        if ibs0_frac <= 0.375 * base:
            return "full-sibling"
        return "second-degree"
    return "second-degree" if rel >= 0.17 else "unrelated"


FIRST_DEGREE = {"first-degree", "parent-child", "full-sibling"}
EXCESS_HET_Z = 5.0  # robust z of the autosomal heterozygosity rate above which a DNA file is treated as a possible mixture


def pair_calls(pairs: pd.DataFrame, sheet: pd.DataFrame, min_sites: int = 300, mismatch_below: float = MISMATCH_BELOW,
               mixed: set | None = None, same: float = SAME, first: float = FIRST) -> pd.DataFrame:
    """One row per expected same-individual pair, per recorded parent-child pair, and per unexpected close pair.

    A file in `mixed` (excess heterozygosity, a possible mixture) looks related to many people; its pairs give no
    relationship evidence: recorded relatives become NOT_TESTABLE and no unexpected-relative conflict is raised."""
    mixed = mixed or set()
    s = sheet.set_index("sample")
    pairs = pairs.assign(**{c: pd.to_numeric(pairs[c]) for c in ("relatedness", "ibs0", "n")})  # a new frame: the caller's stays as it was
    bl = ibs0_baseline(pairs)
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
                "n_sites": p.n, "observed": observed(p.relatedness, p.ibs0 / max(p.n, 1), bl, same, first)}
        if p.n < min_sites:
            expected = "same" if ia == ib else None
            if expected:
                rows.append({**base, "expected": expected, "call": "NOT_TESTABLE", "conflict": None})
            continue
        if (a in mixed or b in mixed) and ia != ib:
            if (ia, ib) in parents or (ib, ia) in parents:
                rows.append({**base, "expected": "parent-child", "call": "NOT_TESTABLE", "conflict": None})
            continue
        if ia == ib:
            call = "MATCH" if p.relatedness >= same else "MISMATCH" if p.relatedness < mismatch_below else "AMBIGUOUS"
            rows.append({**base, "expected": "same", "call": call, "conflict": 1 if call == "MISMATCH" else None})
        elif p.relatedness >= same:
            rows.append({**base, "expected": "different", "call": "MISMATCH", "conflict": 2})
        elif (ia, ib) in parents or (ib, ia) in parents:
            ok = base["observed"] in ("parent-child", "first-degree")
            if pd.isna(p.ibs0) or pd.isna(p.relatedness):   # no IBS0 / relatedness: no evidence either way, never a failure
                rows.append({**base, "expected": "parent-child", "call": "NOT_TESTABLE", "conflict": None})
                continue
            rows.append({**base, "expected": "parent-child", "call": "MATCH" if ok else "MISMATCH",
                         "conflict": None if ok else 3})
        elif base["observed"] in FIRST_DEGREE and s.at[a, "family"] and s.at[b, "family"] \
                and not set(s.at[a, "family"].split("|")) & set(s.at[b, "family"].split("|")):
            # both families recorded and different; an unrecorded family is no evidence of a conflict
            rows.append({**base, "expected": "unrelated", "call": "MISMATCH", "conflict": 4})
    cols = ["sample_a", "sample_b", "pair_type", "expected", "observed", "relatedness", "ibs0", "n_sites", "call", "conflict"]
    return pd.DataFrame(rows, columns=cols)


def dna_sex(samples: pd.DataFrame, excess_het_z: float = EXCESS_HET_Z, x_het_male_max: float = X_HET_MALE_MAX,
            x_het_female_min: float = X_HET_FEMALE_MIN, y_present_min: float = Y_PRESENT_MIN, y_absent_max: float = Y_ABSENT_MAX) -> pd.DataFrame:
    """Sex from X heterozygosity relative to the autosomes and, where depth exists, Y depth relative to autosomes."""
    num = ["n_het", "n_hom_ref", "n_hom_alt", "X_het", "X_n", "Y_depth_mean", "Y_n", "depth_mean"]
    # build numeric columns anew (assigning into string columns keeps them strings with pandas >= 3); a column that somalier did not write is missing
    d = samples.assign(**{c: pd.to_numeric(samples[c] if c in samples else pd.Series(np.nan, index=samples.index), errors="coerce") for c in num})
    auto_het = d.n_het / (d.n_het + d.n_hom_ref + d.n_hom_alt)
    x_het = (d.X_het / d.X_n) / auto_het
    y = d.Y_depth_mean / d.depth_mean
    # Y depth only counts where Y sites were measured with depth (a genotype-only VCF or a sites file without Y has
    # Y depth 0, which is not evidence of a female)
    has_y = (d.depth_mean > 0) & (d.Y_n > 0) & y.notna()
    # X heterozygosity relative to the autosomes: about 0 in males (hemizygous X), about 0.5-1 in females
    male = (x_het < x_het_male_max) & (~has_y | (y > y_present_min))
    female = (x_het > x_het_female_min) & (~has_y | (y < y_absent_max))
    sex = pd.Series("unknown", index=d.index).mask(male, "male").mask(female, "female")
    contamination = pd.to_numeric(d.get("contamination_charr"), errors="coerce")  # somalier >= 0.3.7 (CHARR)
    # excess heterozygosity: a mixture of two individuals is heterozygous at far more sites than anyone else
    med = auto_het.median()
    mad = 1.4826 * (auto_het - med).abs().median()
    het_z = (auto_het - med) / mad if mad > 0 else auto_het * 0
    return pd.DataFrame({"sample": d.sample_id, "x_het_ratio": x_het, "y_depth_ratio": y.where(has_y),
                         "sex_predicted": sex, "contamination": contamination, "het_rate": auto_het,
                         "het_rate_z": het_z, "excess_heterozygosity": het_z > excess_het_z})


def sex_conflicts(pred: pd.DataFrame, sheet: pd.DataFrame) -> pd.DataFrame:
    m = pred.merge(sheet[["sample", "sex"]].rename(columns={"sex": "sex_recorded"}), on="sample")
    rec = m.sex_recorded.str.lower().fillna("")
    known = rec.isin(["male", "female"]) & m.sex_predicted.isin(["male", "female"])
    m["conflict"] = (known & (rec != m.sex_predicted)).map({True: 5, False: None})
    return m


def ancestry_conflicts(anc: pd.DataFrame, sheet: pd.DataFrame, call_rate: pd.Series | None = None, min_call_rate: float = 0.8) -> pd.DataFrame:
    """somalier ancestry output vs an optional 'ancestry' column (super-population label) in the sample sheet.

    A file that has genotypes at fewer than `min_call_rate` of the ancestry sites (typical for exome-only calls at sites
    outside the targets) is NOT_TESTABLE: the classifier then drifts to the majority population, so its call is no evidence."""
    anc = anc.rename(columns={"sample_id": "sample"})[["sample", "predicted_ancestry"]].copy()
    anc["call_rate"] = anc["sample"].map(call_rate) if call_rate is not None else np.nan
    low = (anc.call_rate < min_call_rate).fillna(False)
    anc.loc[low, "predicted_ancestry"] = "NOT_TESTABLE"
    if "ancestry" not in sheet:
        return anc.assign(ancestry_recorded=None, conflict=None)
    m = anc.merge(sheet[["sample", "ancestry"]].rename(columns={"ancestry": "ancestry_recorded"}), on="sample")
    known = m.ancestry_recorded.fillna("").ne("") & m.predicted_ancestry.ne("NOT_TESTABLE")
    m["conflict"] = (known & (m.ancestry_recorded != m.predicted_ancestry)).map({True: 6, False: None})
    return m


def run(pairs_tsv: str, samples_tsv: str, sheet: pd.DataFrame, ancestry_tsv: str | None = None,
        min_sites: int = 300, min_call_rate: float = 0.8, same: float = SAME, first: float = FIRST,
        mismatch_below: float = MISMATCH_BELOW, excess_het_z: float = EXCESS_HET_Z, **sex_cuts) -> dict[str, pd.DataFrame]:
    """sex_cuts: x_het_male_max, x_het_female_min, y_present_min, y_absent_max of dna_sex."""
    dna_rows = sheet[sheet.modality.isin(["dna", "array"])]
    samples = _read(samples_tsv)
    # X and autosomal heterozygosity are DNA signals (RNA shows skewed X inactivation and allelic imbalance), so the
    # per-file DNA QC is computed on DNA and array files only
    qc = dna_sex(samples[samples.sample_id.isin(dna_rows["sample"])], excess_het_z, **sex_cuts)
    mixed = set(qc.loc[qc.excess_heterozygosity, "sample"])
    out = {"pairs": pair_calls(_read(pairs_tsv), sheet, min_sites, mismatch_below, mixed, same, first),
           "sex": sex_conflicts(qc, dna_rows)}
    if ancestry_tsv:
        called = samples.n_het + samples.n_hom_ref + samples.n_hom_alt
        out["ancestry"] = ancestry_conflicts(_read(ancestry_tsv), sheet, pd.Series((called / called.max()).to_numpy(), index=samples.sample_id), min_call_rate)
    return out
