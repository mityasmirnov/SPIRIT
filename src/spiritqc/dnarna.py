"""DNA-RNA identity from RNA variant calls (no alignments needed).

RNA variant calls are sparse: a site is listed only where an alternative allele was called. The score is therefore one-sided: for an RNA
with alternative-allele calls at common SNP sites, a DNA sample scores the share of those sites where it carries at least one alternative
allele, among the sites where the DNA has a genotype (a missing DNA genotype is no evidence). The RNA of a person scores near 1 on its own DNA
(allelic expression and calling errors lower it a little) and near the population share on other people.

Calls (thresholds as validated on real exome / RNA pairs): MATCH own score >= 0.90; MISMATCH own score < 0.80 and another person's DNA >= 0.90;
AMBIGUOUS otherwise; NOT_TESTABLE with fewer than 100 RNA calls at the sites or fewer than 500 genotyped sites of the DNA.
"""
from __future__ import annotations

import gzip

import numpy as np
import pandas as pd

from . import InputError

T_SAME, T_CONFLICT = 0.90, 0.80
MIN_CALLS, MIN_CALLED = 100, 500
_GT = {"0/0": 0, "0|0": 0, "0/1": 1, "1/0": 1, "0|1": 1, "1|0": 1, "1/1": 2, "1|1": 2}


def _open(path: str):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def read_dna_matrix(vcf: str) -> tuple[np.ndarray, list[str], dict[tuple, int]]:
    """Genotypes of a multi-sample VCF at the common sites: alt dosage int8 (samples x sites, -1 missing), samples, site -> column
    ((chrom without 'chr', pos, ref, alt))."""
    cols, key, samples = [], {}, []
    with _open(vcf) as f:
        for line in f:
            if line.startswith("##"):
                continue
            t = line.rstrip("\n").split("\t")
            if line.startswith("#"):
                samples = t[9:]
                continue
            if "," in t[4]:
                continue
            key[(t[0].replace("chr", ""), int(t[1]), t[3], t[4])] = len(cols)
            cols.append(np.fromiter((_GT.get(x[:3], -1) for x in t[9:]), np.int8, count=len(samples)))
    if not samples or not cols:
        raise InputError(f"{vcf}: the DNA genotype VCF has no {'sample columns' if not samples else 'biallelic sites'}")
    return np.stack(cols, axis=1), samples, key


def read_rna_calls(vcf: str, key: dict[tuple, int], pass_only: bool = True) -> list[int]:
    """Columns of the DNA matrix at which this RNA VCF carries an alternative allele (PASS records of the same chrom / pos / ref / alt)."""
    out = []
    with _open(vcf) as f:
        for line in f:
            if line.startswith("#"):
                continue
            t = line.rstrip("\n").split("\t")
            if pass_only and t[6] not in ("PASS", "."):
                continue
            i = key.get((t[0].replace("chr", ""), int(t[1]), t[3], t[4]))
            if i is None or len(t) < 10:
                continue
            gt = t[9].split(":")[0]
            if "1" in gt:
                out.append(i)
    return out


def scores(dos: np.ndarray, calls: list[int], min_called: int = MIN_CALLED) -> tuple[np.ndarray, np.ndarray]:
    """Per DNA sample: share of the RNA's alt calls it carries among the sites it has a genotype at, and the number of those sites."""
    d = dos[:, np.asarray(calls, dtype=int)]
    called = (d >= 0).sum(axis=1)
    carry = (d >= 1).sum(axis=1)
    return np.where(called >= min_called, carry / np.maximum(called, 1), np.nan), called


def call(sheet: pd.DataFrame, dos: np.ndarray, samples: list[str], key: dict[tuple, int], t_same: float = T_SAME,
         t_conflict: float = T_CONFLICT, min_calls: int = MIN_CALLS, min_called: int = MIN_CALLED) -> pd.DataFrame:
    """Pair table (spirit.pairs layout) for every RNA row of the sheet with a VCF in `file`, against the DNA rows of the same individual.
    MATCH own score >= t_same; MISMATCH own score < t_conflict and another person's DNA >= t_same; NOT_TESTABLE with fewer than
    min_calls RNA calls at the sites or fewer than min_called genotyped sites of the DNA."""
    pos = {s: i for i, s in enumerate(samples)}
    dna = sheet[sheet.modality.isin(["dna", "array"]) & sheet["sample"].isin(pos)]
    ind_of = dict(zip(dna["sample"], dna.individual))
    rows = []
    files = sheet.get("file", pd.Series("", index=sheet.index))
    is_vcf = files.astype(str).str.contains(r"\.(?:vcf|vcf\.gz|bcf)$", regex=True)   # an alignment (BAM / CRAM) in `file` is not an RNA variant call
    for r in sheet[(sheet.modality == "rna") & files.ne("") & is_vcf].itertuples():
        own = [s for s, i in ind_of.items() if i == r.individual]
        if not own:
            continue
        calls = read_rna_calls(r.file, key)
        if len(calls) < min_calls:
            rows += [{"sample_a": s, "sample_b": r.sample, "pair_type": "DNA-RNA genotype", "expected": "same", "score": np.nan,
                      "n_sites": len(calls), "call": "NOT_TESTABLE", "conflict": np.nan} for s in own]
            continue
        sc, called = scores(dos, calls, min_called)
        other = np.array([ind_of.get(s) != r.individual for s in samples]) & ~np.isnan(sc)
        best_other = float(np.nanmax(np.where(other, sc, np.nan))) if other.any() else np.nan
        for s in own:
            v = sc[pos[s]]
            c = ("NOT_TESTABLE" if np.isnan(v) else "MATCH" if v >= t_same else
                 "MISMATCH" if v < t_conflict and best_other >= t_same else "AMBIGUOUS")
            rows.append({"sample_a": s, "sample_b": r.sample, "pair_type": "DNA-RNA genotype", "expected": "same",
                         "score": None if np.isnan(v) else round(float(v), 4), "n_sites": int(called[pos[s]]), "call": c,
                         "conflict": 1 if c == "MISMATCH" else np.nan, "best_other": None if np.isnan(best_other) else round(best_other, 4)})
    return pd.DataFrame(rows)
