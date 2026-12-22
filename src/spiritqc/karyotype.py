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

# DNA: X het ratio above x_het_female_min = two X, below x_het_male_max = one X; Y depth ratio above y_present_min = Y present,
# below y_absent_max = absent. One definition, shared with dna.dna_sex.
from .dna import X_HET_FEMALE_MIN, X_HET_MALE_MAX, Y_ABSENT_MAX, Y_PRESENT_MIN


def _votes(r: pd.Series, x_het_male_max: float = X_HET_MALE_MAX, x_het_female_min: float = X_HET_FEMALE_MIN,
           y_present_min: float = Y_PRESENT_MIN, y_absent_max: float = Y_ABSENT_MAX) -> dict[str, int]:
    v = {"x2": 0, "x1": 0, "y1": 0, "y0": 0}
    x = pd.to_numeric(r.get("x_het_ratio"), errors="coerce")
    if pd.notna(x):
        v["x2" if x > x_het_female_min else "x1" if x < x_het_male_max else "x2"] += 1 if (x > x_het_female_min or x < x_het_male_max) else 0
    y = pd.to_numeric(r.get("y_depth_ratio"), errors="coerce")
    if pd.notna(y):
        v["y1" if y > y_present_min else "y0" if y < y_absent_max else "y1"] += 1 if (y > y_present_min or y < y_absent_max) else 0
    low = str(r.get("reliability", "")).lower() == "low"
    for col, hi, lo in (("xist_high", "x2", "x1"), ("y_high", "y1", "y0")):
        s = str(r.get(col, "")).lower()
        if s in ("yes", "true"):
            v[hi] += 1
        elif s in ("no", "false") and not low:
            v[lo] += 1
    return v


def flag(sex: pd.DataFrame, sheet: pd.DataFrame, **sex_cuts) -> pd.DataFrame:
    """sex: the per-file sex tables of all modalities (sample, x_het_ratio, y_depth_ratio, xist_high, y_high where present).
    Returns one row per flagged individual: individual, karyotype, confidence, evidence. Confidence is "high" when the Y comes from a DNA
    file or from two or more files, otherwise "low": a Y signal in a single RNA file can also come from a mixed (contaminated) RNA.
    sex_cuts: x_het_male_max, x_het_female_min, y_present_min, y_absent_max (defaults: the cuts of dna.dna_sex)."""
    m = sex.merge(sheet[["sample", "individual", "modality"]], on="sample", how="inner")
    rows = []
    for ind, g in m.groupby("individual"):
        tot = {"x2": 0, "x1": 0, "y1": 0, "y0": 0}
        files, y_files, y_dna = set(), set(), False
        for _, r in g.iterrows():
            for k, n in _votes(r, **sex_cuts).items():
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


# chrX without the pseudo-autosomal regions. hg19: PAR1 60,001-2,699,520 and PAR2 154,931,044-155,260,560 excluded;
# GRCh38: PAR1 10,001-2,781,479 and PAR2 155,701,383-156,030,895 excluded
NON_PAR = {"hg19": (2_699_521, 154_931_043), "GRCh38": (2_781_480, 155_701_382)}
NON_PAR_HG19 = NON_PAR["hg19"]


def extra_x_origin(trio: pd.DataFrame, non_par: tuple[int, int] = NON_PAR_HG19, min_sites: int = 30) -> dict:
    """Origin of the extra X of an XXY-like child from the X genotypes of the trio (genotypes written 0/1, 1/1, ./. = no call).
    trio: columns pos, child, mother, father; sites outside non_par (NON_PAR[build], default hg19) are dropped. A caller that lists variants only (GATK) gives no 0/0: ./. is hom-ref OR not covered,
    so only the called side of each test carries weight.

      A  mother called 1/1, father no call: a child het here carries an allele the mother cannot give -> the father's X.
      B  father called 1/1, mother no call: a child het here carries the father's allele.
      C  mother 0/1, father no call: a child with two maternal X (meiosis I error of the mother) is het at nearly every such site; a child with one
         maternal and one paternal X is het at about half of them.
    paternal: A and B het shares >= 0.6 and C het share < 0.8. maternal meiosis I: A and B shares <= 0.1 and C share >= 0.8. Otherwise inconclusive.
    Mosaics and the sex-chromosome distinction of meiosis I / II in the father are not resolved. Returns counts, shares and the call."""
    t = trio[(trio.pos >= non_par[0]) & (trio.pos <= non_par[1])].copy()
    for c in ("child", "mother", "father"):
        t[c] = t[c].replace({"0|1": "0/1", "1|0": "0/1", "1|1": "1/1", "0|0": "0/0"})

    def share(mask):
        # a child no-call is no evidence of a paternal allele (hom-ref or uncovered): it counts against it
        n = int(mask.sum())
        return n, (float((t.loc[mask, "child"] == "0/1").mean()) if n else float("nan"))

    na, a = share((t.mother == "1/1") & (t.father == "./."))
    nb, b = share((t.father == "1/1") & (t.mother == "./."))
    nc, c = share((t.mother == "0/1") & (t.father == "./."))
    out = {"sites_A": na, "het_share_A": a, "sites_B": nb, "het_share_B": b, "sites_C": nc, "het_share_C": c}
    if min(na, nb, nc) < min_sites:
        out["origin"] = "inconclusive (too few informative sites)"
    elif a >= 0.6 and b >= 0.6 and c < 0.8:
        out["origin"] = "paternal (the child carries the father's X next to a maternal X; the father passed X and Y)"
    elif a <= 0.1 and b <= 0.1 and c >= 0.8:
        out["origin"] = "maternal, meiosis I (two different maternal X, no paternal X allele)"
    else:
        out["origin"] = "inconclusive"
    return out
