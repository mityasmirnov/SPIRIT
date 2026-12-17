"""DNA-RNA identity from RNA variant calls: own DNA matches, a swapped RNA is a MISMATCH, sparse RNA is not testable."""
import gzip

import numpy as np
import pandas as pd

from spiritqc import dnarna


def _study(tmp_path, n_people=6, n_sites=3000, seed=1):
    rng = np.random.default_rng(seed)
    g = rng.binomial(2, rng.uniform(0.2, 0.5, n_sites), (n_people, n_sites))
    sites = [("1", 1000 + 10 * i, "A", "C") for i in range(n_sites)]
    names = [f"D{i}" for i in range(n_people)]
    gt = {0: "0/0", 1: "0/1", 2: "1/1"}
    with gzip.open(tmp_path / "dna.vcf.gz", "wt") as f:
        f.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(names) + "\n")
        for j, (c, p, r, a) in enumerate(sites):
            f.write(f"{c}\t{p}\t.\t{r}\t{a}\t.\tPASS\t.\tGT\t" + "\t".join(gt[x] for x in g[:, j]) + "\n")
    rows = []
    for i in range(n_people):  # RNA of person i: alt calls where the person carries an allele (80 % of those, expression)
        carry = np.flatnonzero(g[i] > 0)
        keep = rng.random(len(carry)) < 0.8
        with gzip.open(tmp_path / f"r{i}.vcf.gz", "wt") as f:
            f.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tR\n")
            for j in carry[keep]:
                f.write(f"1\t{sites[j][1]}\t.\tA\tC\t.\tPASS\t.\tGT\t0/1\n")
        rows += [(f"D{i}", f"I{i}", "dna", ""), (f"R{i}", f"I{i}", "rna", str(tmp_path / f"r{i}.vcf.gz"))]
    return pd.DataFrame(rows, columns=["sample", "individual", "modality", "file"])


def test_match_mismatch_and_not_testable(tmp_path):
    sheet = _study(tmp_path)
    sheet.loc[sheet["sample"] == "R3", "individual"] = "I4"   # R3 recorded as person 4, but it is person 3's RNA
    sheet.loc[sheet["sample"] == "R4", "individual"] = "I3"
    dos, samples, key = dnarna.read_dna_matrix(str(tmp_path / "dna.vcf.gz"))
    out = dnarna.call(sheet, dos, samples, key).set_index(["sample_a", "sample_b"])
    assert out.at[("D0", "R0"), "call"] == "MATCH" and out.at[("D1", "R1"), "call"] == "MATCH"
    assert out.at[("D4", "R3"), "call"] == "MISMATCH" and out.at[("D3", "R4"), "call"] == "MISMATCH"   # swapped labels
    open(tmp_path / "r5.vcf.gz", "wb").close()
    with gzip.open(tmp_path / "r5.vcf.gz", "wt") as f:
        f.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tR\n1\t1000\t.\tA\tC\t.\tPASS\t.\tGT\t0/1\n")
    assert dnarna.call(sheet, dos, samples, key).set_index(["sample_a", "sample_b"]).at[("D5", "R5"), "call"] == "NOT_TESTABLE"
