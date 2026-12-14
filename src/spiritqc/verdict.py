"""Combine all checks into one pair table and one per-sample verdict, plus MultiQC custom-content tables."""
from __future__ import annotations

import pandas as pd

from .dna import CONFLICTS

ORDER = {"MISMATCH": 0, "AMBIGUOUS": 1, "MATCH": 2, "NOT_TESTABLE": 3}


def samples(sheet: pd.DataFrame, pairs: pd.DataFrame, sex: pd.DataFrame, ancestry: pd.DataFrame | None,
            max_contamination: float = 0.03) -> pd.DataFrame:
    """Per sample: worst call over its expected pairs (or NOT_TESTABLE without pairs), predicted sex, contamination
    estimate (DNA), conflict list. Status: fail on a MISMATCH or a conflict, check on AMBIGUOUS or contamination."""
    pairs = pairs.assign(conflict=pairs.get("conflict"))  # expression checks have calls, no DNA conflict class
    long = pd.concat([pairs.rename(columns={"sample_a": "sample"}), pairs.rename(columns={"sample_b": "sample"})])
    conf = [long[["sample", "conflict"]], sex[["sample", "conflict"]]]
    if ancestry is not None:
        conf.append(ancestry[["sample", "conflict"]])
    conf = pd.concat(conf).dropna()
    rows = []
    for r in sheet.itertuples():
        mine = long[long["sample"] == r.sample]
        calls = sorted(mine.call, key=ORDER.get)
        cs = sorted({int(c) for c in conf.loc[conf["sample"] == r.sample, "conflict"]})
        sx = sex.loc[sex["sample"] == r.sample, "sex_predicted"]
        cont = sex.loc[sex["sample"] == r.sample].get("contamination", pd.Series(dtype=float)).dropna()
        contaminated = bool(len(cont)) and cont.iloc[0] > max_contamination
        rows.append({"sample": r.sample, "individual": r.individual, "modality": r.modality,
                     "identity": calls[0] if calls else "NOT_TESTABLE", "n_pairs": len(mine),
                     "sex_recorded": r.sex or "", "sex_predicted": sx.iloc[0] if len(sx) else "",
                     "contamination": cont.iloc[0] if len(cont) else None,
                     "conflicts": "; ".join(CONFLICTS[c] for c in cs), "status": "fail" if cs or "MISMATCH" in calls
                     else "check" if "AMBIGUOUS" in calls or contaminated else "pass"})
    return pd.DataFrame(rows)


def mqc(table: pd.DataFrame, section: str, description: str, path: str) -> None:
    """Write a MultiQC custom-content table (header lines + TSV)."""
    with open(path, "w") as f:
        f.write(f"# id: 'spirit_{section.lower().replace(' ', '_')}'\n# section_name: '{section}'\n"
                f"# description: '{description}'\n# plot_type: 'table'\n")
        table.to_csv(f, sep="\t", index=False)
