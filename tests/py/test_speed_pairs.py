"""dna.pair_calls and pedigree.review run their rules only on the pairs that can give a row. The result must be the
same rows, in the same order, with the same values as running the rules on every pair.

The reference below is a copy of the two loops as they were before the prefilter (they share dna.observed and
pedigree.individuals with the package). If the rules of pair_calls or review are changed on purpose, change the copy
in the same way."""
import time

import numpy as np
import pandas as pd
from pandas.testing import assert_frame_equal

from spiritqc import cli, dna, pedigree, simulate


# ---- reference: the loops over every pair ---------------------------------------------------------------------------
def ref_read(path):
    df = pd.read_csv(path, sep="\t", dtype=str)
    df.columns = [c.lstrip("#") for c in df.columns]
    return df


def ref_baseline(pairs):
    u = pairs[pairs.relatedness < 0.1]
    return float((u.ibs0 / u.n).median()) if len(u) >= 50 else None


def ref_pair_calls(pairs, sheet, min_sites=300, mismatch_below=0.5, mixed=None):
    mixed = mixed or set()
    s = sheet.set_index("sample")
    for c in ("relatedness", "ibs0", "n"):
        pairs[c] = pd.to_numeric(pairs[c])
    bl = ref_baseline(pairs)
    parents = {(r.father, r.individual) for r in sheet.itertuples() if r.father} | \
              {(r.mother, r.individual) for r in sheet.itertuples() if r.mother}
    rows = []
    for p in pairs.itertuples():
        a, b = p.sample_a, p.sample_b
        if a not in s.index or b not in s.index:
            continue
        ia, ib = s.at[a, "individual"], s.at[b, "individual"]
        pair_type = "-".join(sorted([s.at[a, "modality"].upper(), s.at[b, "modality"].upper()]))
        base = {"sample_a": a, "sample_b": b, "pair_type": pair_type, "relatedness": p.relatedness, "ibs0": p.ibs0,
                "n_sites": p.n, "observed": dna.observed(p.relatedness, p.ibs0 / max(p.n, 1), bl)}
        if p.n < min_sites:
            expected = "same" if ia == ib else None
            if expected:
                rows.append({**base, "expected": expected, "call": "NOT_TESTABLE", "conflict": None})
            continue
        if (a in mixed or b in mixed) and ia != ib:
            if (ia, ib) in parents or (ib, ia) in parents:
                rows.append({**base, "expected": "parent-child", "call": "NOT_TESTABLE", "conflict": None})
            continue
        if ia == ib:
            call = "MATCH" if p.relatedness >= dna.SAME else "MISMATCH" if p.relatedness < mismatch_below else "AMBIGUOUS"
            rows.append({**base, "expected": "same", "call": call, "conflict": 1 if call == "MISMATCH" else None})
        elif p.relatedness >= dna.SAME:
            rows.append({**base, "expected": "different", "call": "MISMATCH", "conflict": 2})
        elif (ia, ib) in parents or (ib, ia) in parents:
            ok = base["observed"] in ("parent-child", "first-degree")
            if pd.isna(p.ibs0) or pd.isna(p.relatedness):
                rows.append({**base, "expected": "parent-child", "call": "NOT_TESTABLE", "conflict": None})
                continue
            rows.append({**base, "expected": "parent-child", "call": "MATCH" if ok else "MISMATCH",
                         "conflict": None if ok else 3})
        elif base["observed"] in dna.FIRST_DEGREE and s.at[a, "family"] and s.at[b, "family"] \
                and not set(s.at[a, "family"].split("|")) & set(s.at[b, "family"].split("|")):
            rows.append({**base, "expected": "unrelated", "call": "MISMATCH", "conflict": 4})
    cols = ["sample_a", "sample_b", "pair_type", "expected", "observed", "relatedness", "ibs0", "n_sites", "call", "conflict"]
    return pd.DataFrame(rows, columns=cols)


def ref_review(sheet, pairs, sex=None, mixed=None):
    ind = pedigree.individuals(sheet, sex)
    mixed = mixed or set()
    rows = []

    def add(issue, a, b, evidence, suggestion):
        rows.append({"issue": issue, "family": ind.at[a, "family"] if a in ind.index else "", "individual_a": a,
                     "individual_b": b, "evidence": evidence, "suggestion": suggestion})

    for i, r in ind.iterrows():
        if r.molecular_sex and r.sex in pedigree.PED_SEX and r.sex != r.molecular_sex:
            add("sex", i, "", f"recorded {r.sex}, molecular {r.molecular_sex}", "correct the recorded sex or check the samples")
    for i, r in ind.iterrows():
        for par, want in ((r.father, "male"), (r.mother, "female")):
            if par in ind.index:
                s = ind.at[par, "molecular_sex"] or ind.at[par, "sex"]
                if s in pedigree.PED_SEX and s != want:
                    add("parent sex", par, i, f"recorded as {'father' if want == 'male' else 'mother'}, sex {s}",
                        "swap father and mother, or correct the sex")

    s2i = {s: i for i, s in ind.dna_sample.items() if s}
    allp = pairs.copy()
    for c in ("relatedness", "ibs0", "n"):
        allp[c] = pd.to_numeric(allp[c])
    bl = ref_baseline(allp)
    p = allp[allp.sample_a.isin(s2i) & allp.sample_b.isin(s2i)]
    obs = {}
    for r in p.itertuples():
        if r.sample_a in mixed or r.sample_b in mixed:
            continue
        a, b = s2i[r.sample_a], s2i[r.sample_b]
        o = dna.observed(r.relatedness, r.ibs0 / max(r.n, 1), bl)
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
        elif o == "first-degree" and key not in recorded_pc:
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
    ped = pd.DataFrame({"family": ind.family.str.split("|").str[0].replace("", None).fillna(ind.index.to_series()),
                        "individual": ind.index, "father": ind.father.replace("", "0"),
                        "mother": ind.mother.replace("", "0")})
    ped["sex"] = [pedigree.PED_SEX.get(r.sex) or pedigree.PED_SEX.get(r.molecular_sex, "0") for r in ind.itertuples()]
    ped["phenotype"] = "0"
    extra = []
    for col, sx in (("father", "1"), ("mother", "2")):
        for i, r in ped[ped[col] != "0"].iterrows():
            if r[col] not in ped.individual.values and r[col] not in [e["individual"] for e in extra]:
                extra.append({"family": r.family, "individual": r[col], "father": "0", "mother": "0", "sex": sx,
                              "phenotype": "0"})
    ped = pd.concat([ped, pd.DataFrame(extra, columns=ped.columns)], ignore_index=True)
    return ped.sort_values(["family", "individual"]).reset_index(drop=True), rev


# ---- synthetic tables -----------------------------------------------------------------------------------------------
LEVELS = [0.0, 0.0, 0.0, 0.0, 0.05, 0.0999, 0.1, 0.17, 0.25, 0.3499, 0.35, 0.4999, 0.5, 0.5, 0.79, 0.8, 1.0]


def fuzz(seed):
    """A small random study with every kind of row: several files per individual (dna, array, rna), parents that are
    sampled, unsampled or not first-degree, families with '|', files missing from the sheet, repeated pairs, missing
    numbers, too few sites, mixed files. Returns sheet, pairs, sex, mixed."""
    rng = np.random.default_rng(seed)
    ind = [f"I{i}" for i in range(int(rng.integers(4, 32)))]
    fams = [f"F{k}" for k in range(max(2, len(ind) // 3))]
    rows = []
    for i in ind:
        fam = ["", rng.choice(fams), "|".join(rng.choice(fams, 2, replace=False))][rng.choice(3, p=[0.15, 0.7, 0.15])]
        par = [["", rng.choice(ind), "UNSAMPLED"][rng.choice(3, p=[0.6, 0.3, 0.1])] for _ in range(2)]
        sx = rng.choice(["male", "female", ""])
        for k in range(rng.choice([0, 1, 1, 1, 2, 3])):
            mod = rng.choice(["dna", "dna", "dna", "array", "rna", "protein"])
            rows.append({"sample": f"{mod}_{i}_{k}", "individual": i, "family": str(fam), "father": str(par[0]),
                         "mother": str(par[1]), "sex": str(sx), "modality": str(mod)})
    sheet = pd.DataFrame(rows, columns=["sample", "individual", "family", "father", "mother", "sex", "modality"])
    geno = sheet[sheet.modality != "protein"]
    files = geno["sample"].tolist() + ["NOT_IN_SHEET_1", "NOT_IN_SHEET_2"]
    who = dict(zip(geno["sample"], geno.individual))
    links = set(zip(geno.father, geno.individual)) | set(zip(geno.mother, geno.individual))
    recs = []
    for x in range(len(files)):
        for y in range(x + 1, len(files)):
            if rng.random() < 0.1:
                continue
            a, b = (files[x], files[y]) if rng.random() < 0.5 else (files[y], files[x])
            ia, ib = who.get(a), who.get(b)
            rel = rng.choice(LEVELS) + rng.choice([0.0, rng.normal(0, 0.01)])
            if ia is not None and ia == ib and rng.random() < 0.6:
                rel = rng.choice([0.9, 0.99, 1.0])
            elif ((ia, ib) in links or (ib, ia) in links) and rng.random() < 0.6:
                rel = 0.5
            rec = {"sample_a": a, "sample_b": b, "relatedness": rel, "ibs0": int(rng.choice([0, 0, 3, 150, 400, 700])),
                   "n": int(rng.choice([0, 100, 299, 300, 5000, 10000, 10000, 10000]))}
            recs += [rec] if rng.random() > 0.05 else [rec, {**rec, "sample_a": b, "sample_b": a, "relatedness": float(rng.choice(LEVELS))}]
    pairs = pd.DataFrame(recs, columns=["sample_a", "sample_b", "relatedness", "ibs0", "n"])
    pairs = pairs.iloc[rng.permutation(len(pairs))].reset_index(drop=True)
    if seed % 4:  # missing numbers (the columns become float); every fourth seed keeps whole-number columns
        for c, share in (("relatedness", 0.03), ("ibs0", 0.03), ("n", 0.02)):
            pairs[c] = pairs[c].astype(float).mask(rng.random(len(pairs)) < share)
    mixed = set(rng.choice(files, int(rng.integers(0, 3)), replace=False).tolist())
    sex = None
    if seed % 5:
        sex = pd.DataFrame({"sample": geno["sample"], "sex_predicted": rng.choice(["male", "female", "unknown"], len(geno))})
    return sheet, pairs, sex, mixed


def all_pairs(n, seed=0):
    """Every pair of n DNA / array files, as a relatedness tool writes it: trios, some second files of one individual,
    and a few planted errors; nearly all pairs are unrelated. Returns sheet, pairs."""
    rng = np.random.default_rng(seed)
    n_ind = n - n // 50                                   # the last n // 50 files are second files of individuals
    who = np.r_[np.arange(n_ind), rng.choice(n_ind, n - n_ind, replace=False)]
    trio = np.arange(n_ind) < 0.6 * n_ind                 # triples (father, mother, child); the rest are singletons
    child = trio & (np.arange(n_ind) % 3 == 2)
    name = np.array([f"IND{i:05d}" for i in range(n_ind)])
    ind = pd.DataFrame({"individual": name, "family": [f"FAM{i // 3 if t else i:05d}" for i, t in enumerate(trio)],
                        "father": np.where(child, np.roll(name, 2), ""), "mother": np.where(child, np.roll(name, 1), ""),
                        "sex": np.where(np.arange(n_ind) % 3 == 0, "male", "female")})
    sheet = ind.iloc[who].reset_index(drop=True)
    sheet.insert(0, "sample", [f"S{i:05d}" for i in range(n)])
    sheet["modality"] = np.where(np.arange(n) < n_ind, "dna", "array")
    a, b = np.triu_indices(n, 1)
    ia, ib = who[a], who[b]
    rel = rng.normal(0, 0.02, len(a)).round(4)
    ibs0 = rng.binomial(10000, 0.07, len(a))
    pc = child[ib] & ((ia == ib - 1) | (ia == ib - 2)) | child[ia] & ((ib == ia - 1) | (ib == ia - 2))
    rel[pc], ibs0[pc] = 0.5, 2
    rel[ia == ib] = 0.99
    planted = rng.choice(len(a), 12, replace=False)       # wrong files, unrecorded relatives, a broken parent link
    rel[planted[:4]], rel[planted[4:8]], ibs0[planted[4:8]] = 0.98, 0.5, 2
    rel[np.flatnonzero(pc)[:3]] = 0.01
    smp = sheet["sample"].to_numpy()
    return sheet, pd.DataFrame({"sample_a": smp[a], "sample_b": smp[b], "relatedness": rel, "ibs0": ibs0,
                                "n": rng.integers(9000, 10001, len(a))})


def write_pairs(pairs, path):
    """As somalier writes it: '#' before the first name, more columns than the rules read."""
    out = pairs.rename(columns={"sample_a": "#sample_a"})
    out.insert(3, "ibs2", 1)
    out.assign(hets_a=7, expected_relatedness=-1.0).to_csv(path, sep="\t", index=False)


# ---- tests ----------------------------------------------------------------------------------------------------------
def same_result(sheet, pairs, sex, mixed, path):
    """Old and new on the same table, from memory and from a file; returns the new (calls, review)."""
    calls = dna.pair_calls(pairs.copy(), sheet, mixed=mixed)
    assert_frame_equal(calls, ref_pair_calls(pairs.copy(), sheet, mixed=mixed), check_exact=True)
    ped, rev = pedigree.review(sheet, pairs.copy(), sex, mixed)
    ref_ped, ref_rev = ref_review(sheet, pairs.copy(), sex, mixed)
    assert_frame_equal(rev, ref_rev, check_exact=True)
    assert_frame_equal(ped, ref_ped, check_exact=True)
    write_pairs(pairs, path)
    assert_frame_equal(dna.pair_calls(dna.read_pairs(path), sheet, 299, mixed=mixed),
                       ref_pair_calls(ref_read(path), sheet, 299, mixed=mixed), check_exact=True)
    assert_frame_equal(pedigree.review(sheet, dna.read_pairs(path), sex, mixed)[1],
                       ref_review(sheet, ref_read(path), sex, mixed)[1], check_exact=True)
    return calls, rev


def test_same_result_on_the_synthetic_study(tmp_path):
    for n_ind in (24, 60):                                # 60 individuals: enough unrelated pairs for an IBS0 baseline
        st = simulate.study(n_ind=n_ind, n_genes=200)
        pairs, samples = simulate.somalier_tables(st)
        sheet = st["sheet"].fillna("")
        calls, rev = same_result(sheet, pairs.rename(columns={"#sample_a": "sample_a"}), None, set(), tmp_path / "p.tsv")
        assert (calls.conflict == 2).sum() == 1 and (rev.issue == "same genotype").sum() == 1   # the planted DNA mix-up
    # the files of the study as the pipeline reads them
    cli.main(["simulate", "--outdir", str(tmp_path)])
    sheet, p = cli.read_sheet(str(tmp_path / "samplesheet.csv")), str(tmp_path / "somalier.pairs.tsv")
    out = dna.run(p, str(tmp_path / "somalier.samples.tsv"), sheet)["pairs"]
    assert_frame_equal(out, ref_pair_calls(ref_read(p), sheet), check_exact=True)
    assert len(out) == 9
    for new, old in zip(pedigree.review(sheet, dna.read_pairs(p)), ref_review(sheet, ref_read(p))):
        assert_frame_equal(new, old, check_exact=True)


def test_same_result_on_random_tables(tmp_path):
    seen_calls, seen_issues = set(), set()
    for seed in range(40):
        calls, rev = same_result(*fuzz(seed), tmp_path / "p.tsv")
        seen_calls |= set(zip(calls.expected, calls.call, calls.conflict.fillna(0).astype(int)))
        seen_issues |= set(rev.issue)
    # the random tables reach every rule, so the comparison is not empty
    assert seen_calls >= {("same", "MATCH", 0), ("same", "AMBIGUOUS", 0), ("same", "MISMATCH", 1), ("same", "NOT_TESTABLE", 0),
                          ("different", "MISMATCH", 2), ("parent-child", "MATCH", 0), ("parent-child", "MISMATCH", 3),
                          ("parent-child", "NOT_TESTABLE", 0), ("unrelated", "MISMATCH", 4)}
    assert seen_issues == {"sex", "parent sex", "recorded parent not first-degree", "same genotype",
                           "first-degree across families", "first-degree relatives not recorded",
                           "parent-child not recorded", "siblings without shared parents"}


def test_reader_keeps_the_values_of_the_text_reader(tmp_path):
    rng = np.random.default_rng(0)
    x = np.r_[rng.normal(0, 0.3, 20000), 2 * rng.normal(0.1, 0.2, 20000).astype(np.float32).astype(float)]
    pairs = pd.DataFrame({"sample_a": [f"{i:03d}" for i in range(len(x))], "sample_b": "7", "relatedness": x,
                          "ibs0": rng.integers(0, 900, len(x)).astype(float), "n": rng.integers(0, 10000, len(x))})
    pairs.loc[::100, ["relatedness", "ibs0"]] = np.nan
    write_pairs(pairs, tmp_path / "p.tsv")                 # 17 significant digits, empty cells, names that look like numbers
    new, old = dna.read_pairs(str(tmp_path / "p.tsv")), ref_read(str(tmp_path / "p.tsv"))
    assert list(new.columns) == ["sample_a", "sample_b", "relatedness", "ibs0", "n"]
    assert new.sample_a.tolist() == old.sample_a.tolist() and new.sample_b.tolist() == old.sample_b.tolist()
    for c in ("relatedness", "ibs0", "n"):
        want = pd.to_numeric(old[c])
        assert new[c].dtype == want.dtype and np.array_equal(new[c].to_numpy(), want.to_numpy(), equal_nan=True), c
    (tmp_path / "e.tsv").write_text("#sample_a\tsample_b\trelatedness\tibs0\tibs2\tn\n")   # one DNA file: no pairs
    sheet = fuzz(1)[0]
    assert_frame_equal(dna.pair_calls(dna.read_pairs(str(tmp_path / "e.tsv")), sheet),
                       ref_pair_calls(ref_read(str(tmp_path / "e.tsv")), sheet))


def test_every_pair_of_1000_files_is_fast():
    """499,500 pairs took about half a minute per function when the rules ran on every pair; now well under a second."""
    sheet, pairs = all_pairs(1000)
    t = time.perf_counter()
    calls = dna.pair_calls(pairs, sheet)
    ped, rev = pedigree.review(sheet, pairs)
    assert time.perf_counter() - t < 10
    assert (calls.conflict == 1).sum() == 0 and (calls.conflict == 2).sum() == 4 and (calls.conflict == 3).sum() == 3
    assert (calls.call == "MATCH").sum() >= 380 and len(ped) == 980 and len(rev) >= 11
