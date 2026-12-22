"""Pedigree curation: a curated PED file for drawing tools, and a review table of corrections suggested by the
genetics.

The recorded pedigree (family, father, mother, sex in the sample sheet) is compared with the genotype relationships
(somalier relatedness + IBS0, see dna.observed) and with the molecular sex. Nothing is changed silently: the PED keeps
the recorded links, uses the molecular sex only where the record has none, and every disagreement becomes a row of the
review table with its evidence and a suggestion.
"""
from __future__ import annotations

import pandas as pd

from . import dna

PED_SEX = {"male": "1", "female": "2"}


def individuals(sheet: pd.DataFrame, sex: pd.DataFrame | None) -> pd.DataFrame:
    """One row per individual: family, parents, recorded sex, molecular sex (agreeing DNA / RNA calls), DNA file."""
    first = lambda s: next((x for x in s if x), "")  # noqa: E731
    ind = sheet.groupby("individual").agg(family=("family", first), father=("father", first),
                                          mother=("mother", first), sex=("sex", first))
    dna_rows = sheet[sheet.modality.isin(["dna", "array"])]
    ind["dna_sample"] = dna_rows.groupby("individual")["sample"].first()
    ind["molecular_sex"] = ""
    if sex is not None and len(sex):
        rel = sex[sex.get("reliability", pd.Series("high", index=sex.index)).ne("low")]
        k = rel[rel.sex_predicted.isin(["male", "female"])].merge(sheet[["sample", "individual"]], on="sample")
        cons = k.groupby("individual").sex_predicted.agg(lambda s: s.iloc[0] if s.nunique() == 1 else "")
        ind["molecular_sex"] = cons.reindex(ind.index).fillna("")
    return ind.fillna("")


def review(sheet: pd.DataFrame, pairs: pd.DataFrame, sex: pd.DataFrame | None = None,
           mixed: set | None = None, same: float = dna.SAME, first: float = dna.FIRST) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Return (ped, review). pairs: somalier pairs (sample_a, sample_b, relatedness, ibs0, n) of DNA / array files."""
    ind = individuals(sheet, sex)
    mixed = mixed or set()
    rows = []

    def add(issue, a, b, evidence, suggestion):
        rows.append({"issue": issue, "family": ind.at[a, "family"] if a in ind.index else "", "individual_a": a,
                     "individual_b": b, "evidence": evidence, "suggestion": suggestion})

    # sex: recorded vs molecular, and parents of the wrong sex
    for i, r in ind.iterrows():
        if r.molecular_sex and r.sex in PED_SEX and r.sex != r.molecular_sex:
            add("sex", i, "", f"recorded {r.sex}, molecular {r.molecular_sex}", "correct the recorded sex or check the samples")
    for i, r in ind.iterrows():
        for par, want in ((r.father, "male"), (r.mother, "female")):
            if par in ind.index:
                s = ind.at[par, "molecular_sex"] or ind.at[par, "sex"]
                if s in PED_SEX and s != want:
                    add("parent sex", par, i, f"recorded as {'father' if want == 'male' else 'mother'}, sex {s}",
                        "swap father and mother, or correct the sex")

    # genetic relationships between individuals with DNA
    s2i = {s: i for i, s in ind.dna_sample.items() if s}
    allp = pairs.copy()
    for c in ("relatedness", "ibs0", "n"):
        allp[c] = pd.to_numeric(allp[c])
    bl = dna.ibs0_baseline(allp)  # baseline from every pair of the run, not only the recorded individuals
    p = allp[allp.sample_a.isin(s2i) & allp.sample_b.isin(s2i)]
    obs = {}
    for r in p.itertuples():
        if r.sample_a in mixed or r.sample_b in mixed:
            continue  # a possible mixture looks related to everyone
        a, b = s2i[r.sample_a], s2i[r.sample_b]
        o = dna.observed(r.relatedness, r.ibs0 / max(r.n, 1), bl, same, first)
        obs[frozenset((a, b))] = (o, r.relatedness, r.ibs0 / max(r.n, 1))
    ev = lambda o, rel, f: f"{o}: relatedness {rel:.2f}, IBS0 fraction {f:.4f}"  # noqa: E731

    recorded_pc = {frozenset((i, r.father)) for i, r in ind.iterrows() if r.father} | \
                  {frozenset((i, r.mother)) for i, r in ind.iterrows() if r.mother}
    for key in recorded_pc:
        if key in obs and obs[key][0] not in ("parent-child", "first-degree"):
            a, b = sorted(key)
            add("recorded parent not first-degree", a, b, ev(*obs[key]), "remove or check the parent link")
    for key, (o, rel, f) in obs.items():
        a, b = sorted(key)
        same_family = bool(set(ind.at[a, "family"].split("|")) & set(ind.at[b, "family"].split("|"))) \
            if ind.at[a, "family"] and ind.at[b, "family"] else False
        if o == "same":
            add("same genotype", a, b, ev(o, rel, f), "same person under two ids, or a sample mix-up")
        elif o in dna.FIRST_DEGREE and not same_family:
            add("first-degree across families", a, b, ev(o, rel, f), "merge the families or check the labels")
        elif o == "first-degree" and key not in recorded_pc:  # no IBS0 baseline: degree known, type not
            add("first-degree relatives not recorded", a, b, ev(o, rel, f), "record as parent and child or as siblings")
        elif o == "parent-child" and key not in recorded_pc:
            add("parent-child not recorded", a, b, ev(o, rel, f),
                "add the parent link (which is the parent: use age or generation)")
        elif o == "full-sibling":
            pa, pb = (ind.at[a, "father"], ind.at[a, "mother"]), (ind.at[b, "father"], ind.at[b, "mother"])
            if pa != pb or not any(pa):
                add("siblings without shared parents", a, b, ev(o, rel, f),
                    "record the same father and mother (add unsampled parents if needed)")

    rev = pd.DataFrame(rows, columns=["issue", "family", "individual_a", "individual_b", "evidence", "suggestion"])

    # curated PED: recorded links; sex from the record, else the molecular sex; unsampled parents as their own rows
    ped = pd.DataFrame({"family": ind.family.str.split("|").str[0].replace("", None).fillna(ind.index.to_series()),
                        "individual": ind.index, "father": ind.father.replace("", "0"),
                        "mother": ind.mother.replace("", "0")})
    ped["sex"] = [PED_SEX.get(r.sex) or PED_SEX.get(r.molecular_sex, "0") for r in ind.itertuples()]
    ped["phenotype"] = "0"
    extra = []
    for col, sx in (("father", "1"), ("mother", "2")):
        for i, r in ped[ped[col] != "0"].iterrows():
            if r[col] not in ped.individual.values and r[col] not in [e["individual"] for e in extra]:
                extra.append({"family": r.family, "individual": r[col], "father": "0", "mother": "0", "sex": sx,
                              "phenotype": "0"})
    ped = pd.concat([ped, pd.DataFrame(extra, columns=ped.columns)], ignore_index=True)
    return ped.sort_values(["family", "individual"]).reset_index(drop=True), rev
