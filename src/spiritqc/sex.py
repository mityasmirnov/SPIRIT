"""Molecular sex from expression (RNA or protein).

Score = mean standardised log level of chrY genes minus the standardised XIST level (XIST is absent from most proteomes;
then the score is the chrY mean alone). The scores are fitted with two Gaussian components (male = upper); a sample is
called when its posterior is at least 0.9, otherwise "unknown"; if one component fits better, every sample is "unknown".
"""
from __future__ import annotations

import numpy as np
import pandas as pd

# Broadly expressed X-degenerate chrY genes (mostly detectable as proteins too) and XIST.
CHRY = ["RPS4Y1", "DDX3Y", "EIF1AY", "KDM5D", "UTY", "USP9Y", "ZFY", "NLGN4Y", "TXLNGY", "PRKY"]
# Proteins: only markers with Y-specific peptides; KDM5D, USP9Y and UTY protein groups share peptides with their X
# paralogues (KDM5C, USP9X, UTX), so they do not separate the sexes
CHRY_PROTEIN = ["RPS4Y1", "DDX3Y", "EIF1AY"]
XIST = "XIST"


def score(m: pd.DataFrame, log: bool, markers: list[str] | None = None) -> pd.Series:
    """m: features x samples indexed by gene symbol; markers: the chrY genes to use (default CHRY)."""
    x = np.log2(m.astype(float) + 1) if log else m.astype(float)
    z = x.sub(x.mean(axis=1), axis=0).div(x.std(axis=1).where(lambda s: s > 0), axis=0)
    # missing in a sample = not detected = lowest level of that gene in the cohort
    z = z.apply(lambda r: r.fillna(r.min()), axis=1)
    y = z.loc[z.index.intersection(markers or CHRY)]
    if y.empty:
        raise ValueError("no chrY genes found (expects gene symbols, e.g. RPS4Y1, DDX3Y)")
    s = y.mean()
    if XIST in z.index:
        s = s - z.loc[XIST]
    return s


def components(m: pd.DataFrame, log: bool, markers: list[str] | None = None) -> pd.DataFrame:
    """The two parts of `score` kept apart: mean standardised chrY level (y_z) and XIST level (xist_z, NaN without XIST)."""
    x = np.log2(m.astype(float) + 1) if log else m.astype(float)
    z = x.sub(x.mean(axis=1), axis=0).div(x.std(axis=1).where(lambda s: s > 0), axis=0)
    z = z.apply(lambda r: r.fillna(r.min()), axis=1)
    y = z.loc[z.index.intersection(markers or CHRY)].mean()
    xist = z.loc[XIST] if XIST in z.index else pd.Series(np.nan, index=z.columns)
    return pd.DataFrame({"y_z": y, "xist_z": xist})


def _gmm2(v: np.ndarray, iters: int = 200) -> tuple[np.ndarray, float, float]:
    """1-D two-component Gaussian mixture by EM. Returns P(upper component | v), and the BIC of the 2- and
    1-component fits."""
    mu = np.percentile(v, [25, 75]).astype(float)
    sd = np.full(2, v.std() / 2 + 1e-6)
    w = np.array([0.5, 0.5])
    for _ in range(iters):
        dens = w * np.exp(-0.5 * ((v[:, None] - mu) / sd) ** 2) / sd
        r = dens / dens.sum(1, keepdims=True)
        n = r.sum(0)
        w, mu = n / len(v), (r * v[:, None]).sum(0) / n
        sd = np.sqrt((r * (v[:, None] - mu) ** 2).sum(0) / n) + 1e-6
    ll2 = np.log((w * np.exp(-0.5 * ((v[:, None] - mu) / sd) ** 2) / (sd * np.sqrt(2 * np.pi))).sum(1)).sum()
    ll1 = (-0.5 * ((v - v.mean()) / v.std()) ** 2 - np.log(v.std() * np.sqrt(2 * np.pi))).sum()
    up = int(np.argmax(mu))
    return r[:, up], -2 * ll2 + 5 * np.log(len(v)), -2 * ll1 + 2 * np.log(len(v))


def call(s: pd.Series, min_posterior: float = 0.9) -> pd.DataFrame:
    """Two sexes = two components of the score (upper = male). A sample is called when its posterior is at least
    min_posterior, otherwise 'unknown'. If one component fits better (BIC), the cohort is one sex and every sample
    is 'unknown': the score cannot tell which sex that is."""
    v = s.to_numpy(float)
    ok = np.isfinite(v)
    sex = np.full(len(v), "unknown", dtype=object)
    post = np.full(len(v), np.nan)
    if ok.sum() >= 10:
        pm, bic2, bic1 = _gmm2(v[ok])
        if bic2 < bic1:
            post[ok] = pm
            sex[ok] = np.where(pm >= min_posterior, "male", np.where(pm <= 1 - min_posterior, "female", "unknown"))
    return pd.DataFrame({"sample": s.index, "sex_score": v, "p_male": post, "sex_predicted": sex})
