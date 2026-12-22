"""Identity matching from expression: RNA-protein, protein-protein and RNA-RNA.

Two matrices (features x samples) are standardised per feature, the top principal components (batch, cell state) are
removed, and every sample of A is correlated with every sample of B over the shared features. A true pair shows a
correlation that stands out from the sample's correlations with everyone else.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

CALLS = ("MATCH", "AMBIGUOUS", "MISMATCH", "NOT_TESTABLE")
T_DUPLICATE = 8.0  # robust z from both sides above which two files of different individuals are a possible duplicate (class 8)


def read_matrix(path: str) -> pd.DataFrame:
    """Features x samples; first column = feature id. TSV / CSV (optionally gzipped) or parquet."""
    if str(path).endswith(".parquet"):
        df = pd.read_parquet(path)
        return df.set_index(df.columns[0]) if isinstance(df.index, pd.RangeIndex) else df
    sep = "," if ".csv" in str(path) else "\t"
    return pd.read_csv(path, sep=sep, index_col=0)


def standardise(m: pd.DataFrame, log: bool, group: dict | None = None) -> pd.DataFrame:
    """log2(x+1) if asked; per-sample median removed (sequencing depth, protein loading); then median / MAD per
    feature, clipped at +-6. group (sample -> condition): each group's per-feature median is removed before the
    scaling, so the scale is the spread within a group and a large group effect is neither clipped nor a component."""
    x = np.log2(m.astype(float) + 1) if log else m.astype(float)
    x = center_batches(x - x.median(), group, min_n=1)
    med = x.median(axis=1)
    mad = (x.sub(med, axis=0)).abs().median(axis=1) * 1.4826
    z = x.sub(med, axis=0).div(mad.where(mad > 1e-6), axis=0)
    return z.clip(-6, 6)


def center_batches(z: pd.DataFrame, batch: dict | None, min_n: int = 3) -> pd.DataFrame:
    """Subtract each batch's per-feature median (batches with fewer than min_n samples are left as they are)."""
    if not batch:
        return z
    b = pd.Series([batch.get(c, "") for c in z.columns], index=z.columns)
    out = z.copy()
    for _, cols in b.groupby(b).groups.items():
        if len(cols) >= min_n:
            out[cols] = z[cols].sub(z[cols].median(axis=1), axis=0)
    return out


def remove_pcs(z: pd.DataFrame, k: int) -> pd.DataFrame:
    """Remove the top k sample-space components (missing values count as 0 in the SVD, stay missing).

    Off by default: replicate columns of one individual form strong components themselves, so removing PCs can erase
    exactly the signal a replicate check needs. Prefer batch centring; use PCs only for unrecorded structure."""
    if k <= 0:
        return z
    x = np.nan_to_num(z.to_numpy(), nan=0.0)
    u, s, vt = np.linalg.svd(x, full_matrices=False)
    k = min(k, len(s))
    low = (u[:, :k] * s[:k]) @ vt[:k]
    return pd.DataFrame(np.where(np.isfinite(z), z - low, np.nan), index=z.index, columns=z.columns)


def corr(a: pd.DataFrame, b: pd.DataFrame, min_features: int) -> tuple[pd.DataFrame, int]:
    """Pearson correlation of every A column with every B column over features finite in both whole matrices."""
    shared = a.index.intersection(b.index)
    a, b = a.loc[shared], b.loc[shared]
    ok = a.notna().all(axis=1) & b.notna().all(axis=1)
    n = int(ok.sum())
    if n < min_features:
        return pd.DataFrame(np.nan, index=a.columns, columns=b.columns), n
    # ponytail: complete features only; pairwise-complete per sample pair if sparse proteomes lose too many features
    x, y = a[ok].to_numpy(), b[ok].to_numpy()
    x = (x - x.mean(0)) / (x.std(0) + 1e-12)
    y = (y - y.mean(0)) / (y.std(0) + 1e-12)
    return pd.DataFrame(x.T @ y / n, index=a.columns, columns=b.columns), n


def match(a: pd.DataFrame, b: pd.DataFrame, expected: pd.DataFrame, *, log_a: bool, log_b: bool, pcs: int | None = None, batch: dict | None = None, individual: dict | None = None,
          min_features: int = 200, t_match: float = 4.0, t_mismatch: float = 2.0, condition: dict | None = None,
          t_duplicate: float = T_DUPLICATE) -> pd.DataFrame:
    """Score expected pairs (columns sample_a, sample_b) and call each.

    z = (r_expected - median r of sample_a with all B samples) / (1.4826 * MAD of those r). Calls:
    MATCH if the best partner of sample_a is the expected partner or another file of the same individual (from
    `individual`, sample -> individual) and z >= t_match; MISMATCH if z < t_mismatch;
    AMBIGUOUS otherwise; NOT_TESTABLE if fewer than min_features shared features.

    pcs: principal components removed after batch centring; None = auto, min(20, samples / 40) (none below 40 samples,
    where a component can be the replicates themselves). Larger studies carry hidden structure (cell state, culture,
    run) that hides the individual signal; small studies have too few samples to estimate it.

    condition: sample -> condition (tissue, treatment). With more than one condition among the columns, a pair is
    compared within its condition only: the condition's per-feature median is removed before the scaling, and the
    background of z, the best partner and the duplicate scan take the files of the same condition (columns without a
    condition form a group of their own). The feature scale and the components come from all files, with the number
    of components from the total, so a small condition is not treated as a small study of its own. A recorded pair
    across two conditions is NOT_TESTABLE. With fewer than MIN_CONDITION_PARTNERS possible partners in the condition
    the background is too small for a MISMATCH: such a pair is at most AMBIGUOUS, and no duplicate is reported there.
    """
    cond = None
    if condition is not None and len({condition[c] for c in [*a.columns, *b.columns] if c in condition}) > 1:
        cond = {c: condition.get(c, "") for c in [*a.columns, *b.columns]}
    if pcs is None:
        pcs = min(20, min(a.shape[1], b.shape[1]) // 40)
    elif pcs > min(a.shape[1], b.shape[1]) // 4:   # removing most of the rank removes the signal too
        import warnings
        pcs = min(a.shape[1], b.shape[1]) // 4
        warnings.warn(f"pcs capped at {pcs} (samples // 4)")
    za = remove_pcs(center_batches(standardise(a, log_a, cond), batch), pcs)
    zb = za if b is a else remove_pcs(center_batches(standardise(b, log_b, cond), batch), pcs)
    r, n = corr(za, zb, min_features)
    rows = []
    for sa, sb in expected[["sample_a", "sample_b"]].itertuples(index=False):
        row = {"sample_a": sa, "sample_b": sb, "n_features": n}
        if sa not in r.index or sb not in r.columns or n < min_features or (cond and cond[sa] != cond[sb]):
            rows.append({**row, "call": "NOT_TESTABLE"})
            continue
        rr = r.loc[sa].drop(sa, errors="ignore")  # a sample is never its own partner
        if cond:
            rr = rr[[cond[c] == cond[sa] for c in rr.index]]
        med = rr.median()
        mad = (rr - med).abs().median() * 1.4826
        z = (rr[sb] - med) / mad if mad > 0 else np.nan
        if rr.notna().sum() < 3 or not np.isfinite(z):
            # too few partners (a 2-sample matrix) or no spread in the other correlations: no score, so no MISMATCH
            rows.append({**row, "expected": "same", "r": float(rr[sb]), "call": "NOT_TESTABLE"})
            continue
        best = rr.idxmax()
        same_ind = best == sb or (individual is not None and individual.get(best) == individual.get(sb))
        call = ("MATCH" if same_ind and z >= t_match else "MISMATCH" if not z >= t_mismatch else "AMBIGUOUS")
        if cond and call == "MISMATCH" and len(rr) < MIN_CONDITION_PARTNERS:
            call = "AMBIGUOUS"
        rows.append({**row, "expected": "same", "r": float(rr[sb]), "z": float(z), "rank": int((rr > rr[sb]).sum()) + 1,
                     "best_partner": best, "best_r": float(rr.max()), "call": call})
    if b is a and individual is not None and n >= min_features:
        for g in (pd.Series(r.index, index=r.index).groupby(cond).groups.values() if cond else [r.index]):
            if not cond or len(g) > MIN_CONDITION_PARTNERS:
                rows += duplicates(r.loc[g, g], individual, t_duplicate, n, batch)
    cols = ["sample_a", "sample_b", "n_features", "expected", "r", "z", "rank", "best_partner", "best_r", "call", "conflict"]
    return pd.DataFrame(rows, columns=cols)


MIN_CONDITION_PARTNERS = 8   # same-condition partners a pair needs for a MISMATCH or a duplicate call


def duplicates(r: pd.DataFrame, individual: dict, t: float, n: int, batch: dict | None = None) -> list[dict]:
    """Files of different individuals with the same profile (a duplicated sample, a mislabel, or one person under two
    ids): each is the other's best partner, with z >= t from both sides, and the two are in different batches.

    Files processed together stay similar after batch centring, so within-batch similarity is no evidence; and
    expression similarity is weaker than a shared genotype, so these pairs are a check (class 8), not a failure."""
    best, zbest = {}, {}
    for s in r.index:
        rr = r.loc[s].drop(s, errors="ignore")
        med, mad = rr.median(), (rr - rr.median()).abs().median() * 1.4826
        best[s] = rr.idxmax()
        zbest[s] = (rr.max() - med) / mad if mad > 0 else np.nan
    rows = []
    for s, o in best.items():
        cross = batch is None or batch.get(s, "") != batch.get(o, "")
        if s < o and best.get(o) == s and individual.get(s) != individual.get(o) and zbest[s] >= t and zbest[o] >= t \
                and cross:
            rows.append({"sample_a": s, "sample_b": o, "n_features": n, "expected": "different", "r": float(r.at[s, o]),
                         "z": float(min(zbest[s], zbest[o])), "rank": 1, "best_partner": o, "best_r": float(r.at[s, o]),
                         "call": "MISMATCH", "conflict": 8})
    return rows
