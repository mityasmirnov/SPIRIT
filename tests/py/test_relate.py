"""Every relatedness tool's output becomes the same pair table, and the SPIRIT rules give the same relationships."""
import pandas as pd

from spiritqc import dna, relate

# one parent-child pair (P, C), one full-sibling pair (C, S), and unrelated pairs for the IBS0 baseline
UNREL = [(f"U{i}", f"U{i + 1}") for i in range(60)]


def write(tool, tmp):
    rows = [("P", "C", 0.5, 0.0005, 0.0), ("C", "S", 0.5, 0.0180, 0.25)] + [(a, b, 0.0, 0.07, 1.0) for a, b in UNREL]
    p = tmp / tool
    if tool == "plink2_king":
        p.write_text("#FID1\tIID1\tFID2\tIID2\tNSNP\tHETHET\tIBS0\tKINSHIP\n" + "".join(
            f"{a}\t{a}\t{b}\t{b}\t10000\t0.1\t{i}\t{r / 2}\n" for a, b, r, i, _ in rows))
    elif tool == "akt":
        p.write_text("".join(f"{a}\t{b}\t{z}\t0\t0\t{r / 2}\t10000\n" for a, b, r, _, z in rows))
    elif tool == "plink_genome":
        p.write_text("FID1 IID1 FID2 IID2 RT EZ Z0 Z1 Z2 PI_HAT PHE DST PPC RATIO\n" + "".join(
            f"{a} {a} {b} {b} UN NA {z} 0 0 {r} -1 0.8 1 2\n" for a, b, r, _, z in rows))
    elif tool == "peddy":
        p.write_text("sample_a,sample_b,rel,ibs0,n\n" + "".join(f"{a},{b},{r},{int(i * 10000)},10000\n" for a, b, r, i, _ in rows))
    else:
        p.write_text("#sample_a\tsample_b\trelatedness\tibs0\tn\n" + "".join(
            f"{a}\t{b}\t{r}\t{int(i * 10000)}\t10000\n" for a, b, r, i, _ in rows))
    return p


def test_all_tools_give_the_same_relationships(tmp_path):
    for tool in relate.TOOLS:
        t = relate.read(tool, str(write(tool, tmp_path)))
        assert list(t.columns) == ["sample_a", "sample_b", "relatedness", "ibs0", "n"], tool
        base = dna.ibs0_baseline(t)
        obs = {(a, b): dna.observed(r, i / n, base) for a, b, r, i, n in t.itertuples(index=False)}
        assert obs[("P", "C")] == "parent-child", tool
        assert obs[("C", "S")] == "full-sibling", tool


def test_combine_keeps_somalier_pairs_with_rna():
    sheet = pd.DataFrame({"sample": ["D1", "D2", "R1"], "modality": ["dna", "dna", "rna"]})
    tool = pd.DataFrame({"sample_a": ["D1"], "sample_b": ["D2"], "relatedness": [0.5], "ibs0": [0], "n": [1000]})
    som = pd.DataFrame({"sample_a": ["D1", "D1"], "sample_b": ["D2", "R1"], "relatedness": [0.9, 1.0],
                        "ibs0": [0, 0], "n": [800, 300]})
    out = relate.combine(tool, som, sheet)
    assert set(zip(out.sample_a, out.sample_b)) == {("D1", "D2"), ("D1", "R1")}
    assert out.loc[out.sample_b == "D2", "relatedness"].item() == 0.5  # the tool decides DNA-DNA
