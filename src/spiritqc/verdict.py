"""Combine all checks into one pair table and one per-sample verdict, plus MultiQC custom-content tables."""
from __future__ import annotations

import pandas as pd

from . import InputError, karyotype
from .dna import CONFLICTS

ORDER = {"MISMATCH": 0, "AMBIGUOUS": 1, "MATCH": 2, "NOT_TESTABLE": 3}
CHECK_ONLY = {8, 9, 11, 12}  # weaker evidence (expression duplicate, protein sex): a check, never a failure


def _bridge(pairs: pd.DataFrame, sheet: pd.DataFrame) -> pd.DataFrame:
    """Consensus across edges: a DNA-protein MISMATCH of an individual whose DNA-RNA pair and RNA-protein pair both MATCH contradicts them (two matches
    imply the third) and the DNA-protein score is the weakest of the three: it becomes AMBIGUOUS with conflict 12, a check for the curator."""
    if "pair_type" not in pairs or pairs.empty:
        return pairs
    ind = dict(zip(sheet["sample"], sheet.individual))
    pt = pairs.pair_type.fillna("").astype(str).str.upper()
    who = pairs.sample_a.map(ind)
    dr = set(who[pt.str.startswith("DNA-RNA") & pairs.call.eq("MATCH")])
    rp = set(who[pt.str.startswith("RNA-PROTEIN") & pairs.call.eq("MATCH")])
    bad = pt.eq("DNA-PROTEIN") & pairs.call.eq("MISMATCH") & who.isin(dr & rp)
    if bad.any():
        pairs = pairs.copy()
        pairs.loc[bad, "call"] = "AMBIGUOUS"
        pairs.loc[bad, "conflict"] = 12
    return pairs


def samples(sheet: pd.DataFrame, pairs: pd.DataFrame, sex: pd.DataFrame, ancestry: pd.DataFrame | None,
            max_contamination: float = 0.03, freemix: dict | None = None,
            protein_sex_min_males: int = 20, protein_sex_max_male_share: float = 0.10, sex_cuts: dict | None = None) -> pd.DataFrame:
    """Per sample: worst call over its expected pairs (or NOT_TESTABLE without pairs), predicted sex of this file and
    of every modality of the individual (concordance), contamination estimates (DNA: somalier CHARR, and VerifyBamID2 FREEMIX when run), conflict list. Status: fail on a MISMATCH or a conflict, check on AMBIGUOUS or contamination.
    sex_cuts: the DNA X / Y cuts of the karyotype screen (karyotype.flag), default as dna.dna_sex."""
    if "call" not in pairs:
        raise InputError(f"a pair table has no 'call' column (columns: {list(pairs.columns)})")
    bad = sorted({str(c) for c in pairs.call} - set(ORDER))
    if bad:
        raise InputError(f"unknown call in a pair table: {bad} (one of {list(ORDER)})")
    pairs = pairs.assign(conflict=pairs.get("conflict"))  # expression checks have calls, no DNA conflict class
    pairs = _bridge(pairs, sheet)
    long = pd.concat([pairs.rename(columns={"sample_a": "sample"}), pairs.rename(columns={"sample_b": "sample"})])
    low = sex.get("reliability", pd.Series("high", index=sex.index)).eq("low")
    # a low-reliability sex call (protein) never makes a hard conflict: its discrepancies become class 9 (check)
    # Protein sex can be uncalibrated: where almost no recorded-male protein file is called male (a cohort where the chrY proteins are not detected),
    # a recorded-male file called female is no evidence. The asymmetry applies only then, so a matrix that calls both sexes keeps the full check.
    rec = sex.get("sex_recorded", pd.Series("", index=sex.index)).astype(str).str.lower()
    rec_male = low & rec.eq("male") & sex.sex_predicted.isin(["male", "female"])
    n_rec_male = int(rec_male.sum())
    male_share = float((sex.loc[rec_male, "sex_predicted"] == "male").mean()) if n_rec_male else float("nan")
    uncalibrated = bool(n_rec_male >= protein_sex_min_males and male_share < protein_sex_max_male_share)
    note = (f"protein sex not calibrated in this matrix ({n_rec_male} recorded males, {male_share * 100:.0f} % called male): "
            f"male-recorded / female-called check not applied (absence of a check is not a confirmation)") if uncalibrated else ""
    male_as_female = (rec.eq("male") & sex.sex_predicted.eq("female")) if uncalibrated else pd.Series(False, index=sex.index)
    conf = [long[["sample", "conflict"]], sex.loc[~low, ["sample", "conflict"]],
            sex.loc[low & sex.conflict.notna() & ~male_as_female, ["sample"]].assign(conflict=9)]
    if ancestry is not None:
        conf.append(ancestry[["sample", "conflict"]])
    # cross-modality sex concordance: every file's predicted sex, gathered per individual
    allk = sex.assign(low=low)[sex.sex_predicted.isin(["male", "female"])].merge(
        sheet[["sample", "individual", "modality"]], on="sample")
    by_ind = allk.groupby("individual").apply(
        lambda g: "; ".join(f"{m}={s}" for m, s in sorted(set(zip(g.modality, g.sex_predicted)))), include_groups=False)
    known = allk[~allk.low]  # concordance between reliable modalities (DNA, RNA): a hard conflict
    discordant = known.groupby("individual").sex_predicted.nunique().gt(1)
    conf.append(known.loc[known.individual.map(discordant).fillna(False), ["sample"]].assign(conflict=7))
    consensus = known.groupby("individual").sex_predicted.agg(lambda s: s.iloc[0] if s.nunique() == 1 else "")
    lk = allk[allk.low]
    off = lk.individual.map(consensus).fillna("").ne("") & lk.individual.map(consensus).ne(lk.sex_predicted) \
        & ~(uncalibrated & lk.individual.map(consensus).eq("male") & lk.sex_predicted.eq("female"))
    conf.append(lk.loc[off, ["sample"]].assign(conflict=9))
    conf = pd.concat(conf).dropna()
    bad = sorted({str(c) for c in conf.conflict if pd.to_numeric(c, errors="coerce") not in CONFLICTS})
    if bad:
        raise InputError(f"unknown conflict class in a pair, sex or ancestry table: {bad} (known classes: {sorted(CONFLICTS)})")
    # a karyotype pattern (XXY-like, X0-like) explains the sex disagreements of that individual: they become one check
    kar = karyotype.flag(sex, sheet, **(sex_cuts or {}))
    kar_of = {r.individual: f"{r.karyotype} ({r.confidence} confidence)" for r in kar.itertuples()}
    if len(kar):
        ks = sheet.loc[sheet.individual.isin(kar.individual), "sample"]
        conf = conf[~(conf["sample"].isin(ks) & conf.conflict.isin([5, 7, 9]))]
        conf = pd.concat([conf, pd.DataFrame({"sample": ks, "conflict": 11})])
    rows = []
    for r in sheet.itertuples():
        mine = long[long["sample"] == r.sample]
        calls = sorted(mine.call, key=ORDER.get)
        # a DNA-protein score confirms only part of the correct pairs: AMBIGUOUS there is no reason for a check
        weak = mine.get("pair_type", pd.Series("", index=mine.index)).eq("DNA-PROTEIN") & mine.call.eq("AMBIGUOUS")
        status_calls = set(mine.loc[~weak, "call"])
        # MISMATCH rows of a duplicate pair (class 8) are checks; recorded-pair MISMATCHes fail
        own_calls = set(mine.loc[mine.conflict.ne(8) | mine.conflict.isna(), "call"])
        cs = sorted({int(c) for c in conf.loc[conf["sample"] == r.sample, "conflict"]})
        sx = sex.loc[sex["sample"] == r.sample, "sex_predicted"]
        cont = sex.loc[sex["sample"] == r.sample].get("contamination", pd.Series(dtype=float)).dropna()
        fm = (freemix or {}).get(r.sample)
        mix = sex.loc[sex["sample"] == r.sample].get("excess_heterozygosity", pd.Series(dtype=bool))
        mixed = bool(len(mix)) and str(mix.iloc[0]) == "True"
        contaminated = (bool(len(cont)) and cont.iloc[0] > max_contamination) or (fm is not None and fm > max_contamination)
        rows.append({"sample": r.sample, "individual": r.individual, "modality": r.modality,
                     "identity": calls[0] if calls else "NOT_TESTABLE", "n_pairs": len(mine),
                     "sex_recorded": r.sex or "", "sex_predicted": sx.iloc[0] if len(sx) else "",
                     "sex_by_modality": by_ind.get(r.individual, ""),
                     "karyotype_pattern": kar_of.get(r.individual, ""),
                     "notes": note if (note and r.modality == "protein" and sx.size and sx.iloc[0] == "female" and str(r.sex).lower() == "male") else "",
                     "contamination": cont.iloc[0] if len(cont) else None,
                     "freemix": fm,
                     "excess_heterozygosity": mixed,
                     "conflicts": "; ".join(CONFLICTS[c] for c in cs),
                     "status": "fail" if set(cs) - CHECK_ONLY or "MISMATCH" in own_calls
                     else "check" if set(cs) & CHECK_ONLY or "AMBIGUOUS" in status_calls or contaminated or mixed else "pass"})
    return pd.DataFrame(rows)


def mqc(table: pd.DataFrame, section: str, description: str, path: str) -> None:
    """Write a MultiQC custom-content table (header lines + TSV)."""
    with open(path, "w") as f:
        f.write(f"# id: 'spirit_{section.lower().replace(' ', '_')}'\n# section_name: '{section}'\n"
                f"# description: '{description}'\n# plot_type: 'table'\n")
        table.to_csv(f, sep="\t", index=False)
