"""HeLa replication timing and nascent EU-RNA timing at the RD histone loci: the tables that
analysis.ipynb (sections 2 and 3) plots.

RT: the HeLa-S3 ENCODE track on the Figure 1 scale (gene_rt.to_rt: genome-wide percentile of
10 kb bins; 0 = early, 1 = late). Nascent timing: nascent_timing.py (0 = early, 1 = late).
Genes: protein-coding genes with a nascent timing value and a total EU-RNA TPM > 0
(total TPM = mean TPM over the early, mid and late S-phase libraries; MT-* genes excluded,
see nascent_timing.py).

TPM+RT matched controls: each RD histone gene gets K = 3 control genes genome-wide, without
replacement, by Euclidean distance on the percentile ranks of total TPM and RT among the control
pool genes (RD genes placed on that scale). In each of K rounds the RD genes, in a seeded random
order, each take their nearest unused control. Pool: non-RD genes minus the other histone genes
of the clusters (all_coding.parquet column other_histone) and the replication-independent histone
variant genes. This is the TPM + RT control group of analysis.ipynb section 3 (match_no_replacement), so both use one set.

Test (gene-level): two-sided Mann-Whitney U test of the nascent timing of the RD genes of a locus
against their matched controls (normal approximation with tie and continuity correction), as in
analysis.ipynb section 3.

Windows: HIST1 is chr6:23-33 Mb (Meryet-Figuiere et al. 2014, Fig. 3D); the other loci are
10 Mb centered on the cluster.

Outputs (<outdir>/):
  windows.csv     locus window and cluster extent
  rt_profile.csv  HeLa RT along each window (400 bins)
  genes.csv       every gene with a TSS in a window: RD histone gene of that locus, or other
  matched.csv     every TPM+RT matched pair (all RD genes)
  stats.csv       per locus: n and median of RD and matched genes, and P
  hela_genes.csv  every scored gene (genome-wide): TPM per S-phase library, nascent timing, RT,
                  rd (RD histone gene) and pool (in the control pool); full precision, for section 3

Usage: nascent_rt_eu.py <all_coding.parquet> <histones.parquet> <rt.bigWig> <nascent_timing.csv>
                        <outdir> [--loci HIST1,HIST2]
"""
import argparse
import math
from pathlib import Path

import numpy as np
import pandas as pd
import pyBigWig

import rd_histones
from gene_rt import HOUSEKEEPING, LATE_REF, genome_bins, to_rt, tss_signal

RD_CLUSTERS = ["HIST1", "HIST2", "HIST3", "HIST4"]
RI_VARIANTS = ["H3-3A", "H3-3B", "H2AX", "H2AZ1", "H2AZ2"]
REF_WINDOW = {"HIST1": (23_000_000, 33_000_000)}
WIDTH = 10_000_000
MATCH_ON = ["tpm", "rt"]   # percentile ranks among the control pool genes
K = 3
MIN_RD = 3
N_BINS = 400


class RTScale:
    """RT signal -> Figure 1 scale (gene_rt.to_rt), with the genes' TSS signal as the orientation anchors."""

    def __init__(self, bw, genes):
        self.bw, self.g = bw, genome_bins(bw)
        self.sig = tss_signal(bw, genes.chrom.values, genes.tss.values)
        self.hk = genes.gene_name.isin(HOUSEKEEPING).values
        self.late = genes.gene_name.isin(LATE_REF).values

    def __call__(self, v):
        pad = np.zeros(len(v), bool)
        rt, _ = to_rt(np.concatenate([self.sig, v]), self.g, np.concatenate([self.hk, pad]),
                      np.concatenate([self.late, pad]))
        return rt[len(self.sig):]


def windows(genes):
    rows = []
    for cl, c in genes[genes.rd].groupby("histone_cluster"):
        lo, hi = c.start.min(), c.end.max()
        mid = (lo + hi) // 2
        s, e = REF_WINDOW.get(cl, (max(mid - WIDTH // 2, 0), mid + WIDTH // 2))
        rows.append(dict(locus=cl, chrom=c.chrom.iloc[0], start=int(s), end=int(e), lo=lo, hi=hi))
    return pd.DataFrame(rows).set_index("locus")


def locus_genes(d, name, chrom, s, e):
    # A gene counts as RD only in its own cluster window; RD genes of another cluster are left out.
    g = d[(d.chrom == chrom) & (d.tss >= s) & (d.tss <= e)]
    return g[~g.rd | (g.histone_cluster == name)]


def pool_rank(v, pool):
    """Percentile rank of each value among the control-pool values (mid-rank for ties), so the RD
    genes are placed on the scale of the control pool."""
    p = np.sort(pool)
    lo, hi = np.searchsorted(p, v, "left"), np.searchsorted(p, v, "right")
    return (lo + (hi - lo + 1) / 2) / len(p)


def match(d, seed=0):
    """K controls per RD gene, nearest on percentile ranks among the control pool, without replacement
    (K rounds; in each round the RD genes take their nearest unused control in a seeded random order)."""
    pool = d[d.pool]
    r = pd.DataFrame({c: pool_rank(d[c].to_numpy(), pool[c].to_numpy()) for c in MATCH_ON}, index=d.index)
    rd = d[d.rd]
    P, R = r.loc[pool.index].to_numpy(), r.loc[rd.index].to_numpy()
    D = np.sqrt(((R[:, None, :] - P[None, :, :]) ** 2).sum(-1))
    used = np.zeros(len(pool), bool)
    rng = np.random.default_rng(seed)
    rows = []
    for _ in range(K):
        for i in rng.permutation(len(rd)):
            dist = np.where(used, np.inf, D[i])
            j = int(np.argmin(dist))
            used[j] = True
            a, c = rd.iloc[i], pool.iloc[j]
            rows.append(dict(rd_gene=a.gene_name, cluster=a.histone_cluster, rd_timing=a.timing,
                             gene_name=c.gene_name, timing=c.timing, distance=dist[j], tpm=c.tpm, rt=c.rt))
    return pd.DataFrame(rows)


def mannwhitney(x, y):
    """Two-sided Mann-Whitney U test of x against y: P; normal approximation, tie + continuity correction.
    NaN when x has fewer than MIN_RD values."""
    n1, n2 = len(x), len(y)
    if n1 < MIN_RD:
        return np.nan
    r = pd.Series(np.concatenate([x, y])).rank().to_numpy()
    u = r[:n1].sum() - n1 * (n1 + 1) / 2
    _, t = np.unique(r, return_counts=True)
    n = n1 + n2
    s = math.sqrt(n1 * n2 / 12 * ((n + 1) - (t ** 3 - t).sum() / (n * (n - 1))))
    z = (max(u, n1 * n2 - u) - n1 * n2 / 2 - 0.5) / s
    return min(1.0, math.erfc(z / math.sqrt(2)))


def main():
    ap = argparse.ArgumentParser()
    for a in ("coding", "histones", "rt_track", "nascent", "outdir"):
        ap.add_argument(a)
    ap.add_argument("--loci", default="HIST1,HIST2")
    a = ap.parse_args()
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)

    genes = pd.read_parquet(a.coding)
    h = pd.read_parquet(a.histones)
    rd_histones.check(h)
    h = h[["gene_id", "histone_cluster"]]
    genes = genes.merge(h, on="gene_id", how="left")
    genes["rd"] = genes.histone_cluster.isin(RD_CLUSTERS)
    genes["pool"] = ~genes.rd & ~genes.other_histone & ~genes.gene_name.isin(RI_VARIANTS)
    rts = RTScale(pyBigWig.open(a.rt_track), genes)
    genes["rt"] = rts(rts.sig)
    nascent = pd.read_csv(a.nascent).drop(columns="gene_id").dropna(subset=["timing"])
    d = genes.merge(nascent, on="gene_name").drop_duplicates("gene_name")
    d["tpm"] = (d.tpm_T1 + d.tpm_T2 + d.tpm_T3) / 3
    d["log_tpm"] = np.log10(d.tpm.where(d.tpm > 0))
    d = d.dropna(subset=["log_tpm", "rt"])
    m = match(d)
    win = windows(genes).loc[a.loci.split(",")]

    sel, prof, stats = [], [], []
    for n, w in win.iterrows():
        g = locus_genes(d, n, w.chrom, w.start, w.end)
        sel.append(g.assign(locus=n, group=np.where(g.rd, "RD histone", "other")))
        v = np.array(rts.bw.stats(w.chrom, w.start, w.end, type="mean", nBins=N_BINS), dtype=float)
        x = np.linspace(w.start, w.end, N_BINS + 1)
        prof.append(pd.DataFrame(dict(locus=n, chrom=w.chrom, pos=(x[:-1] + x[1:]) / 2, rt=rts(v))))
        rd = g.timing[g.rd]
        mm = m[m.rd_gene.isin(g.gene_name[g.rd])]
        u = mm.drop_duplicates("gene_name")
        stats.append(dict(locus=n, n_rd=len(rd), median_rd=rd.median(), n_matched=len(u),
                          median_matched=u.timing.median(), p=mannwhitney(rd.to_numpy(), u.timing.to_numpy())))

    win.to_csv(out / "windows.csv")
    pd.concat(prof).to_csv(out / "rt_profile.csv", index=False, float_format="%.5g")
    pd.concat(sel)[["locus", "group", "gene_name", "gene_id", "chrom", "tss", "strand", "timing", "tpm", "rt"]].to_csv(
        out / "genes.csv", index=False, float_format="%.5g")
    m.to_csv(out / "matched.csv", index=False, float_format="%.5g")
    d[
        ["gene_name", "gene_id", "histone_cluster", "chrom", "tss", "tpm_T1", "tpm_T2", "tpm_T3", "timing", "tpm", "rt",
         "rd", "pool"]].to_csv(out / "hela_genes.csv", index=False)
    stats = pd.DataFrame(stats)
    stats.to_csv(out / "stats.csv", index=False, float_format="%.5g")
    print(stats.to_string(index=False, float_format="%.3g"))


if __name__ == "__main__":
    main()
