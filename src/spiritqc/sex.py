"""Molecular sex from expression (RNA or protein).

Score = mean standardised log level of chrY genes minus the standardised XIST level (XIST is absent from most proteomes;
then the score is the chrY mean alone). The cohort is split in two groups by 1-D two-means; samples close to the
boundary are called "unknown".
"""
from __future__ import annotations

import numpy as np
import pandas as pd

# Broadly expressed X-degenerate chrY genes (mostly detectable as proteins too) and XIST.
CHRY = ["RPS4Y1", "DDX3Y", "EIF1AY", "KDM5D", "UTY", "USP9Y", "ZFY", "NLGN4Y", "TXLNGY", "PRKY"]
XIST = "XIST"


def score(m: pd.DataFrame, log: bool) -> pd.Series:
    """m: features x samples indexed by gene symbol."""
    x = np.log2(m.astype(float) + 1) if log else m.astype(float)
    z = x.sub(x.mean(axis=1), axis=0).div(x.std(axis=1).where(lambda s: s > 0), axis=0)
    # missing in a sample = not detected = lowest level of that gene in the cohort
    z = z.apply(lambda r: r.fillna(r.min()), axis=1)
    y = z.loc[z.index.intersection(CHRY)]
    if y.empty:
        raise ValueError("no chrY genes found (expects gene symbols, e.g. RPS4Y1, DDX3Y)")
    s = y.mean()
    if XIST in z.index:
        s = s - z.loc[XIST]
    return s


def call(s: pd.Series, margin: float = 0.25) -> pd.DataFrame:
    """Two-means split of the score; 'unknown' within margin x (gap between group means) of the boundary."""
    v = s.to_numpy()
    lo, hi = np.nanmin(v), np.nanmax(v)
    for _ in range(100):
        cut = (lo + hi) / 2
        lo_new, hi_new = np.nanmean(v[v <= cut]), np.nanmean(v[v > cut])
        if (lo_new, hi_new) == (lo, hi):
            break
        lo, hi = lo_new, hi_new
    cut, gap = (lo + hi) / 2, hi - lo
    sex = np.where(v > cut + margin * gap / 2, "male", np.where(v < cut - margin * gap / 2, "female", "unknown"))
    # one-sex cohort: a split of one normal group gives gap / within-group SD ~ 2.7; two sexes give far more
    within = np.sqrt((np.nanvar(v[v <= cut]) + np.nanvar(v[v > cut])) / 2)
    if not np.isfinite(gap) or gap <= 0 or gap < 4 * within:
        sex[:] = "unknown"
    return pd.DataFrame({"sample": s.index, "sex_score": v, "sex_predicted": sex})
