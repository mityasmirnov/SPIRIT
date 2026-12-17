"""Sex-chromosome karyotype patterns from the sex evidence of every modality of one individual.

Each file votes on two questions: are there two X chromosomes (DNA: X heterozygosity relative to the autosomes; RNA:
XIST high) and is there a Y (DNA: Y depth; RNA, protein: chrY genes high). Patterns that no two-sex model explains are flagged
for a karyotype, instead of being reported as a sex error:

  XXY-like  two X and a Y (47,XXY, mosaics, XX males)        no vote for one X or for no Y
  X0-like   one X and no Y (45,X, mosaics)                   no vote for two X or for a Y

Only individuals with a vote on both questions, from at least two files, can be flagged: one RNA file with XIST and chrY both high
is as likely a mixture of two samples as an XXY, a pattern across files is not. Protein only votes for a Y (low reliability: not
detected is no evidence of no Y). This is a screen, not a diagnosis: the karyotype decides.
"""
from __future__ import annotations

import pandas as pd

X2_MIN, X1_MAX = 0.35, 0.25   # DNA: X het ratio above = two X, below = one X (as dna.dna_sex)
Y_MIN, Y_MAX = 0.2, 0.1       # DNA: Y depth ratio above = Y present, below = absent


def _votes(r: pd.Series) -> dict[str, int]:
    v = {"x2": 0, "x1": 0, "y1": 0, "y0": 0}
    x = pd.to_numeric(r.get("x_het_ratio"), errors="coerce")
    if pd.notna(x):
        v["x2" if x > X2_MIN else "x1" if x < X1_MAX else "x2"] += 1 if (x > X2_MIN or x < X1_MAX) else 0
    y = pd.to_numeric(r.get("y_depth_ratio"), errors="coerce")
    if pd.notna(y):
        v["y1" if y > Y_MIN else "y0" if y < Y_MAX else "y1"] += 1 if (y > Y_MIN or y < Y_MAX) else 0
    low = str(r.get("reliability", "")).lower() == "low"
    for col, hi, lo in (("xist_high", "x2", "x1"), ("y_high", "y1", "y0")):
        s = str(r.get(col, "")).lower()
        if s in ("yes", "true"):
            v[hi] += 1
        elif s in ("no", "false") and not low:
            v[lo] += 1
    return v


def flag(sex: pd.DataFrame, sheet: pd.DataFrame) -> pd.DataFrame:
    """sex: the per-file sex tables of all modalities (sample, x_het_ratio, y_depth_ratio, xist_high, y_high where present).
    Returns one row per flagged individual: individual, karyotype, confidence, evidence. Confidence is "high" when the Y comes from a DNA
    file or from two or more files, otherwise "low": a Y signal in a single RNA file can also come from a mixed (contaminated) RNA."""
    m = sex.merge(sheet[["sample", "individual", "modality"]], on="sample", how="inner")
    rows = []
    for ind, g in m.groupby("individual"):
        tot = {"x2": 0, "x1": 0, "y1": 0, "y0": 0}
        files, y_files, y_dna = set(), set(), False
        for _, r in g.iterrows():
            for k, n in _votes(r).items():
                tot[k] += n
                if n:
                    files.add(r["sample"])
                if n and k == "y1":
                    y_files.add(r["sample"])
                    y_dna = y_dna or r.get("modality") in ("dna", "array")
        if len(files) < 2:
            continue
        if tot["x2"] and tot["y1"] and not tot["x1"] and not tot["y0"]:
            k = "XXY-like"
        elif tot["x1"] and tot["y0"] and not tot["x2"] and not tot["y1"]:
            k = "X0-like"
        else:
            continue
        conf = "high" if (k != "XXY-like" or y_dna or len(y_files) >= 2) else "low"
        rows.append({"individual": ind, "karyotype": k, "confidence": conf, "evidence": f"two-X votes {tot['x2']}, one-X {tot['x1']}, Y present {tot['y1']}, Y absent {tot['y0']}"})
    return pd.DataFrame(rows, columns=["individual", "karyotype", "confidence", "evidence"])
