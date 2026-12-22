"""One pair table from any relatedness tool.

Every tool's output becomes the somalier-like columns that the SPIRIT rules read (spiritqc.dna):
sample_a, sample_b, relatedness (identical about 1, first-degree about 0.5), ibs0 (a count) and n (sites), so that
ibs0 / n is the fraction used by the IBS0 rule. Tools that report the IBD0 probability instead of IBS0 (plink --genome
Z0, akt IBD0) are entered as ibs0 = IBD0 x n: relative to unrelated pairs, IBD0 is also about 0 for parent and child
and about a quarter for full siblings, so the same rule applies.
"""
from __future__ import annotations

import pandas as pd

from . import InputError

TOOLS = ("plink2_king", "akt", "plink_genome", "peddy", "somalier")
N_DEFAULT = 100_000  # tools without a per-pair site count (plink --genome): the IBS0 rule only needs ibs0 / n


def read(tool: str, path: str) -> pd.DataFrame:
    """The pair table of one tool's output file. A file that is not that tool's output (a missing column, text in a number
    column, an empty file) or that has a pair without relatedness, IBS0 or site count gives an InputError with the reason."""
    if tool not in TOOLS:
        raise InputError(f"unknown relatedness tool {tool!r}; one of {TOOLS}")
    try:
        return _read(tool, path)
    except InputError as e:
        raise InputError(f"{path} ({tool}): {e}") from None
    except (KeyError, AttributeError, ValueError) as e:
        raise InputError(f"{path} cannot be read as {tool} output: {e}") from None


def _read(tool: str, path: str) -> pd.DataFrame:
    if tool == "plink2_king":  # plink2 --make-king-table: KINSHIP (kinship scale), IBS0 (fraction), NSNP
        d = pd.read_csv(path, sep="\t", dtype=str)
        d.columns = [c.lstrip("#") for c in d.columns]
        a, b = ("IID1", "IID2") if "IID1" in d else ("ID1", "ID2")
        kin, ibs0, n = (pd.to_numeric(d[c]) for c in ("KINSHIP", "IBS0", "NSNP"))
        return _out(d[a], d[b], 2 * kin, ibs0 * n, n)
    if tool == "akt":  # akt kin: ID1 ID2 IBD0 IBD1 IBD2 KINSHIP NSNP (no header)
        d = pd.read_csv(path, sep=r"\s+", header=None, dtype=str).iloc[:, :7]
        d.columns = ["a", "b", "IBD0", "IBD1", "IBD2", "KINSHIP", "NSNP"]
        n = pd.to_numeric(d.NSNP)
        return _out(d.a, d.b, 2 * pd.to_numeric(d.KINSHIP), pd.to_numeric(d.IBD0) * n, n)
    if tool == "plink_genome":  # plink 1.9 --genome: PI_HAT, Z0
        d = pd.read_csv(path, sep=r"\s+", dtype=str)
        n = pd.Series(N_DEFAULT, index=d.index)
        return _out(d.IID1, d.IID2, pd.to_numeric(d.PI_HAT), pd.to_numeric(d.Z0) * n, n)
    if tool == "peddy":  # peddy ped_check.csv: rel, ibs0, n
        d = pd.read_csv(path, dtype=str)
        return _out(d.sample_a, d.sample_b, pd.to_numeric(d.rel), pd.to_numeric(d.ibs0), pd.to_numeric(d.n))
    if tool == "somalier":  # somalier relate pairs.tsv: already in this form
        d = pd.read_csv(path, sep="\t", dtype=str)
        d.columns = [c.lstrip("#") for c in d.columns]
        return _out(d.sample_a, d.sample_b, pd.to_numeric(d.relatedness), pd.to_numeric(d.ibs0), pd.to_numeric(d.n))


def _out(a, b, rel, ibs0, n) -> pd.DataFrame:
    bad = (rel.isna() | ibs0.isna() | n.isna()).to_numpy()
    if bad.any():
        raise InputError(f"{int(bad.sum())} of {len(bad)} pairs have an empty relatedness, IBS0 or site count "
                         f"(first: {a.values[bad][0]} / {b.values[bad][0]})")
    return pd.DataFrame({"sample_a": a.values, "sample_b": b.values, "relatedness": rel.values,
                         "ibs0": ibs0.round().astype(int).values, "n": n.astype(int).values})


def combine(tool_pairs: pd.DataFrame, somalier_pairs: pd.DataFrame, sheet: pd.DataFrame) -> pd.DataFrame:
    """The relatedness tool decides pairs between DNA / array files; somalier keeps every pair that involves another
    file (DNA-RNA, RNA-RNA), which the tool does not see."""
    dna = set(sheet.loc[sheet.modality.isin(["dna", "array"]), "sample"])
    keep = ~(somalier_pairs.sample_a.isin(dna) & somalier_pairs.sample_b.isin(dna))
    return pd.concat([tool_pairs, somalier_pairs.loc[keep, tool_pairs.columns]], ignore_index=True)
