"""Synthetic study for tests and the test profile: individuals in trios and singletons, RNA and protein matrices that
share an individual signal, and planted errors (one RNA<->protein swap, one recorded-sex error, one protein replicate
from another individual). Also somalier-shaped pairs / samples tables for the genotype rules. No real data."""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from .sex import CHRY, XIST


def study(n_ind: int = 24, n_genes: int = 2000, seed: int = 1) -> dict:
    rng = np.random.default_rng(seed)
    ind = [f"SYN{i:02d}" for i in range(n_ind)]
    sex = rng.choice(["male", "female"], n_ind)
    fam = [f"FAM{i // 3:02d}" if i < 12 else f"FAM{i:02d}" for i in range(n_ind)]  # 4 trios, then singletons
    father = ["" if i >= 12 or i % 3 == 0 else ind[i - i % 3] for i in range(n_ind)]
    sex[[i for i in range(12) if i % 3 == 0]] = "male"  # trio fathers
    genes = [f"G{g:04d}" for g in range(n_genes - len(CHRY) - 1)] + CHRY + [XIST]
    base = rng.normal(8, 2, n_genes)
    person = rng.normal(0, 0.6, (n_genes, n_ind))  # individual-specific expression shared by RNA and protein
    ysig = np.where(np.isin(genes, CHRY)[:, None], np.where(sex == "male", 4.0, -4.0)[None, :], 0)
    xsig = np.where((np.array(genes) == XIST)[:, None], np.where(sex == "female", 4.0, -4.0)[None, :], 0)
    truth = base[:, None] + person + ysig + xsig

    shift = rng.normal(0, 1.5, (n_genes, 3))  # strong per-batch shifts, as in multiplexed proteomics or runs

    def assay(cols, noise, batches=None):
        idx = [ind.index(c) for c in cols]
        x = truth[:, idx] + rng.normal(0, noise, (n_genes, len(idx)))
        if batches is not None:
            x = x + shift[:, batches]
        return x

    rna_ind = ind
    prot_ind = ind + ind[:4]  # replicates for the first four individuals
    rna = pd.DataFrame(np.round(2 ** assay(rna_ind, 0.5)), index=genes, columns=[f"RNA_{i}" for i in rna_ind])
    prot_batch = np.arange(len(prot_ind)) % 3
    prot = pd.DataFrame(assay(prot_ind, 0.7, prot_batch), index=genes,
                        columns=[f"PROT_{i}" for i in ind] + [f"PROT_{i}_rep" for i in ind[:4]])
    prot = prot.drop(index=XIST)  # proteomes do not measure XIST
    # planted errors
    rna[[f"RNA_{ind[20]}", f"RNA_{ind[21]}"]] = rna[[f"RNA_{ind[21]}", f"RNA_{ind[20]}"]].to_numpy()  # RNA swap
    wrong = assay([ind[22]], 0.7, prot_batch[[prot.columns.get_loc(f"PROT_{ind[1]}_rep")]])
    prot[f"PROT_{ind[1]}_rep"] = wrong[np.arange(n_genes) != n_genes - 1, 0]  # wrong replicate
    rec_sex = sex.copy()
    rec_sex[23] = "female" if sex[23] == "male" else "male"  # recorded-sex error

    rows = []
    for mod, cols in (("rna", rna.columns), ("protein", prot.columns)):
        for k, c in enumerate(cols):
            i = ind.index(c.split("_")[1])
            rows.append({"sample": c, "individual": ind[i], "family": fam[i], "father": father[i], "mother": "",
                         "sex": rec_sex[i], "modality": mod,
                         "batch": f"plex{prot_batch[k] + 1}" if mod == "protein" else "run1"})
    for i in range(n_ind):
        rows.append({"sample": f"DNA_{ind[i]}", "individual": ind[i], "family": fam[i], "father": father[i],
                     "mother": "", "sex": rec_sex[i], "modality": "dna", "batch": "dna1"})
    sheet = pd.DataFrame(rows)
    planted = {"rna_swap": [f"RNA_{ind[20]}", f"RNA_{ind[21]}"], "wrong_replicate": f"PROT_{ind[1]}_rep",
               "sex_error": ind[23]}
    return {"sheet": sheet, "rna": rna, "protein": prot, "planted": planted, "sex": dict(zip(ind, sex))}


def somalier_tables(st: dict) -> tuple[pd.DataFrame, pd.DataFrame]:
    """somalier-shaped pairs.tsv / samples.tsv for the DNA samples of a study (planted: one DNA duplicate)."""
    sh = st["sheet"][st["sheet"].modality == "dna"].reset_index(drop=True)
    dup = (sh.loc[22, "sample"], sh.loc[23, "sample"])  # a DNA mix-up: two individuals, one genotype
    rows = []
    for a in range(len(sh)):
        for b in range(a + 1, len(sh)):
            ra, rb = sh.loc[a], sh.loc[b]
            rel = 0.5 if (ra.father == rb.individual or rb.father == ra.individual) else 0.0
            if {ra["sample"], rb["sample"]} == set(dup):
                rel = 0.98
            rows.append({"#sample_a": ra["sample"], "sample_b": rb["sample"], "relatedness": rel, "ibs0": 0, "n": 5000})
    smp = pd.DataFrame({"#family_id": sh.family, "sample_id": sh["sample"], "depth_mean": 30.0, "n_het": 4000,
                        "n_hom_ref": 8000, "n_hom_alt": 3000,
                        "X_n": 300, "X_het": [10 if st["sex"][i] == "male" else 100 for i in sh.individual],
                        "Y_depth_mean": [15.0 if st["sex"][i] == "male" else 0.2 for i in sh.individual], "Y_n": 60})
    return pd.DataFrame(rows), smp


def write(outdir: str, seed: int = 1, genotypes_at: str | None = None, rna_calls_at: str | None = None) -> dict:
    """Write the study. With genotypes_at (a directory or URL prefix), also write the genome, sites and DNA VCF
    (uncompressed: bgzip and index them; see tests/data/make_synthetic.sh) and point the DNA rows at the VCF there.
    With rna_calls_at as well, also one RNA variant-call VCF per RNA sample (rna_vcfs), the RNA rows pointing there."""
    if rna_calls_at and not genotypes_at:
        raise SystemExit("simulate: --rna-calls-at needs --genotypes-at (the RNA calls are derived from the DNA VCF)")
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    st = study(seed=seed)
    if genotypes_at:
        genotype_vcf(st, outdir)
        dna = st["sheet"].modality == "dna"
        st["sheet"].loc[dna, "file"] = f"{genotypes_at}/dna.vcf.gz"
        st["sheet"].loc[dna, "index"] = f"{genotypes_at}/dna.vcf.gz.csi"
        if rna_calls_at:
            rna_vcfs(st, outdir)
            rna = st["sheet"].modality == "rna"
            st["sheet"].loc[rna, "file"] = rna_calls_at + "/" + st["sheet"].loc[rna, "sample"] + ".vcf.gz"
            st["sheet"].loc[rna, "index"] = st["sheet"].loc[rna, "file"] + ".tbi"
    st["sheet"].to_csv(out / "samplesheet.csv", index=False)
    st["rna"].rename_axis("gene").to_csv(out / "rna_counts.tsv", sep="\t")
    st["protein"].rename_axis("gene").round(3).to_csv(out / "protein_log2.tsv", sep="\t")
    pairs, smp = somalier_tables(st)
    pairs.to_csv(out / "somalier.pairs.tsv", sep="\t", index=False)
    smp.to_csv(out / "somalier.samples.tsv", sep="\t", index=False)
    return st


def genotype_vcf(st: dict, outdir: str, n_auto: int = 6000, n_x: int = 600, n_y: int = 60, seed: int = 2,
                 step: int = 20) -> None:
    """Synthetic genome (chr1, chrX, chrY), a somalier sites VCF and a multi-sample DNA VCF (GT:AD:DP) for the DNA
    samples of a study: trio children inherit from the recorded father, SYN22 and SYN23 share one genotype (mix-up),
    and genotypes follow the true sex (SYN23 record is wrong). Uncompressed; bgzip + index them for somalier."""
    rng = np.random.default_rng(seed)
    out = Path(outdir)
    sizes = {"chr1": n_auto * step + 1000, "chrX": n_x * step + 1000, "chrY": n_y * step + 1000}
    seqs = {c: rng.choice(list("ACGT"), n) for c, n in sizes.items()}
    with open(out / "genome.fa", "w") as f, open(out / "genome.fa.fai", "w") as fai:
        for c, s in seqs.items():
            fai.write(f"{c}\t{len(s)}\t{f.tell() + len(c) + 2}\t60\t61\n")
            f.write(f">{c}\n" + "\n".join("".join(s[i:i + 60]) for i in range(0, len(s), 60)) + "\n")
    sites = [(c, 500 + step * i) for c, n in (("chr1", n_auto), ("chrX", n_x), ("chrY", n_y)) for i in range(n)]
    af = rng.uniform(0.2, 0.8, len(sites))
    alt = {}
    for k, (c, p) in enumerate(sites):
        ref = seqs[c][p - 1]
        alt[k] = rng.choice([b for b in "ACGT" if b != ref])
    sh = st["sheet"][st["sheet"].modality == "dna"].reset_index(drop=True)
    ind = list(sh.individual)
    true_sex = {i: st["sex"][i] for i in ind}
    haps = {}
    for i, r in sh.iterrows():  # two haplotypes per individual; trio child takes one from the recorded father
        h = (rng.random((2, len(sites))) < af).astype(int)
        if r.father:  # the paternal haplotype: a recombinant of the father's two, crossovers every ~500 sites
            fa = haps[r.father]
            pick = np.repeat(rng.integers(0, 2, len(sites) // 500 + 1), 500)[:len(sites)]
            h[0] = np.where(pick == 0, fa[0], fa[1])
        haps[r.individual] = h
    haps[ind[23]] = haps[ind[22]].copy()  # the DNA mix-up
    true_sex[ind[23]] = true_sex[ind[22]]
    chrom = np.array([c for c, _ in sites])
    hdr = ["##fileformat=VCFv4.2"] + [f"##contig=<ID={c},length={n}>" for c, n in sizes.items()] + [
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allele depths">',
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">']
    with open(out / "sites.vcf", "w") as s, open(out / "dna.vcf", "w") as v:
        s.write("\n".join(hdr[:4]) + "\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        v.write("\n".join(hdr) + "\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(sh["sample"]) + "\n")
        for k, (c, p) in enumerate(sites):
            ref = seqs[c][p - 1]
            s.write(f"{c}\t{p}\t.\t{ref}\t{alt[k]}\t.\t.\t.\n")
            cells = []
            for i in ind:
                male = true_sex[i] == "male"
                if c == "chrY" and not male:
                    cells.append("./.:0,0:0")
                    continue
                a = haps[i][:, k]
                if c != "chr1" and male:
                    a = np.array([a[0], a[0]])  # hemizygous X and Y in males
                d = 15 if (c != "chr1" and male) else 30
                na = int(a.sum())
                ad = (d - d * na // 2, d * na // 2)
                cells.append(f"{'0/0' if na == 0 else '0/1' if na == 1 else '1/1'}:{ad[0]},{ad[1]}:{d}")
            v.write(f"{c}\t{p}\t.\t{ref}\t{alt[k]}\t50\tPASS\t.\tGT:AD:DP\t" + "\t".join(cells) + "\n")
    # ponytail: X / Y sites carry no pseudo-autosomal region; enough for a sex and identity smoke test


def rna_vcfs(st: dict, outdir: str, share: float = 0.3, seed: int = 4) -> None:
    """One RNA variant-call VCF per RNA sample of a study (<outdir>/<sample>.vcf, uncompressed), from the dna.vcf that genotype_vcf wrote
    there: a call at every expressed autosomal site (a random `share` of the sites) where the DNA recorded for the individual carries an
    alternative allele, and no record elsewhere (RNA calls are sparse). The two RNA samples of the planted swap carry each other's calls."""
    from . import dnarna
    out = Path(outdir)
    dos, samples, key = dnarna.read_dna_matrix(str(out / "dna.vcf"))
    with open(out / "dna.vcf") as f:
        contig = next(line for line in f if line.startswith("##contig=<ID=chr1,"))
    auto = [k for k in key if k[0] == "1"]
    sites = [k for k, expressed in zip(auto, np.random.default_rng(seed).random(len(auto)) < share) if expressed]
    sh = st["sheet"]
    dna_of = dict(zip(sh[sh.modality == "dna"].individual, sh[sh.modality == "dna"]["sample"]))
    source = {r.sample: dna_of[r.individual] for r in sh[sh.modality == "rna"].itertuples()}
    a, b = st["planted"]["rna_swap"]
    source[a], source[b] = source[b], source[a]
    # ponytail: the RNA of the DNA mix-up individual follows the DNA file recorded for it (a MATCH); a faithful RNA of an individual whose
    # own DNA is absent would be AMBIGUOUS. Add that case when the owner-absent rule is evaluated.
    for s, d in source.items():
        g = dos[samples.index(d)]
        with open(out / f"{s}.vcf", "w") as f:
            f.write("##fileformat=VCFv4.2\n" + contig + '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
                    f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{s}\n")
            for k in sites:
                if g[key[k]] > 0:
                    f.write(f"chr1\t{k[1]}\t.\t{k[2]}\t{k[3]}\t50\tPASS\t.\tGT\t{'0/1' if g[key[k]] == 1 else '1/1'}\n")


def dnaprot_study(n_persons: int = 150, n_genes: int = 100, sites_per_gene: int = 8, effect_share: float = 0.7, seed: int = 3) -> dict:
    """Synthetic DNA-protein study: dosages at sites inside genes, protein z of each gene = cis effect of its lead site +
    noise (a share of the genes), a few rare loss alleles, two plexes. Returns the pieces `dnaprot.prepare` takes."""
    rng = np.random.default_rng(seed)
    n_sites = n_genes * sites_per_gene
    geno = rng.binomial(2, rng.uniform(0.25, 0.5, n_sites), (n_persons, n_sites)).astype(np.int8)
    geno[rng.random(geno.shape) < 0.03] = -1
    genes = [f"G{g:03d}" for g in range(n_genes)]
    site_gene = pd.DataFrame({"site": np.arange(n_sites), "gene": np.repeat(genes, sites_per_gene)})
    z = rng.normal(0, 0.7, (n_persons, n_genes))
    has_effect = rng.random(n_genes) < effect_share
    for g in np.flatnonzero(has_effect):
        d = geno[:, g * sites_per_gene].astype(float)
        d[d < 0] = 1.0
        z[:, g] += (1.0 + 0.5 * rng.random()) * (d - d.mean())
    lof = []
    for i in rng.choice(n_persons, 12, replace=False):
        g = int(rng.integers(0, n_genes))
        z[i, g] -= 3.0
        lof.append((f"D{i:03d}", genes[g], 0))
    dna = [f"D{i:03d}" for i in range(n_persons)]
    prot = [f"P{i:03d}" for i in range(n_persons)]
    plex = np.where(np.arange(n_persons) % 2 == 0, "plex1", "plex2")
    return {"geno": geno, "samples": dna, "site_gene": site_gene,
            "gene_z": pd.DataFrame(z, index=prot, columns=genes), "peptide_z": None,
            "lof": pd.DataFrame(lof, columns=["dna", "gene", "hom"]),
            "persons": pd.DataFrame({"dna": dna, "proteome": prot, "plex": plex}),
            "proteomes": pd.DataFrame({"proteome": prot, "plex": plex, "proteins_quantified": 8000, "qc_pass": True})}


def write_dnaprot(outdir: str, seed: int = 3) -> None:
    """Test data for the pipeline option: prepared inputs, a fitted model and a samplesheet; two persons carry a swapped
    proteome label (individual of D000 / D001 point to each other's proteome)."""
    from pathlib import Path
    from . import dnaprot
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    st = dnaprot_study(n_persons=80, n_genes=140, seed=seed)
    dnaprot.prepare(str(out / "prepared"), **st)
    P = dnaprot.Prepared(str(out / "prepared"))
    dnaprot.fit(P, dnaprot.cv_pairs(P, seeds=(46, 47), log=lambda *a: None), str(out / "model"))
    rows = []
    for i, (d, p) in enumerate(zip(st["samples"], st["persons"].proteome)):
        ind = f"I{i:03d}"
        prot = {"D000": "P001", "D001": "P000"}.get(d, p)  # the swap
        rows += [f"{d},{ind},,,,,dna,run1,,", f"{prot},{ind},,,,,protein,run1,,"]
    (out / "samplesheet.csv").write_text("sample,individual,family,father,mother,sex,modality,batch,file,index\n" + "\n".join(rows) + "\n")


def write_dnaprot_inputs(outdir: str, seed: int = 3) -> None:
    """Test data for the pipeline option --dnaprot_fit: the raw inputs of `spiritqc dnaprot-prepare` for the study of
    write_dnaprot (a gzipped multi-sample VCF on two chromosomes, site_gene / gene_z / lof / persons / proteomes tables)
    and the samplesheet with the same swapped proteome label. D000 and D001 are not confirmed pairs, so persons.tsv (the
    persons the model learns from) leaves them out."""
    import gzip
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    st = dnaprot_study(n_persons=80, n_genes=140, seed=seed)
    site = st["site_gene"].site.to_numpy()
    half = len(site) // 2
    sg = st["site_gene"].assign(chrom=np.where(site < half, "chr1", "chr2"), pos=1000 + 100 * np.where(site < half, site, site - half))
    gt = np.array(["./.", "0/0", "0/1", "1/1"])[st["geno"].T + 1]  # sites x samples
    lines = ["##fileformat=VCFv4.2", "##contig=<ID=chr1>", "##contig=<ID=chr2>", '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
             "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(st["samples"])]
    lines += [f"{c}\t{p}\t.\tA\tG\t.\tPASS\t.\tGT\t" + "\t".join(g) for c, p, g in zip(sg.chrom, sg.pos, gt)]
    (out / "dna.vcf.gz").write_bytes(gzip.compress(("\n".join(lines) + "\n").encode(), mtime=0))
    sg[["chrom", "pos", "gene"]].to_csv(out / "site_gene.tsv", sep="\t", index=False)
    st["gene_z"].T.round(3).rename_axis("gene").to_csv(out / "gene_z.tsv", sep="\t")  # genes x proteomes
    st["lof"].to_csv(out / "lof.tsv", sep="\t", index=False)
    st["persons"].iloc[2:].to_csv(out / "persons.tsv", sep="\t", index=False)
    st["proteomes"].to_csv(out / "proteomes.tsv", sep="\t", index=False)
    rows = []
    for i, (d, p) in enumerate(zip(st["samples"], st["persons"].proteome)):
        prot = {"D000": "P001", "D001": "P000"}.get(d, p)  # the swap
        rows += [f"{d},I{i:03d},,,,,dna,run1,,", f"{prot},I{i:03d},,,,,protein,run1,,"]
    (out / "samplesheet.csv").write_text("sample,individual,family,father,mother,sex,modality,batch,file,index\n" + "\n".join(rows) + "\n")
