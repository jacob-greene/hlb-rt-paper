"""Per-gene replication-timing (RT) score from one smoothed hg19 RT bigWig.

Used for every track: the ENCODE wavelet-smoothed tracks and the drug-treatment
tracks of wavelet_rt.py. For every protein-coding gene:
  1. Gene signal. Mean signal over TSS +/- 5 kb. A gene with no data in this
     window has no value.
  2. Orientation. If the mean signal of 11 early housekeeping genes is lower than
     that of 6 late anchor genes, the signal is sign-flipped (high = early).
  3. Genome reference. Mean signal in consecutive 10 kb bins over chr1-22 + chrX.
  4. rt_score = 1 - mid-rank percentile of the gene signal among the genome
     bins. 0 = earliest, 1 = latest.

Signal means use pyBigWig ``stats(type="mean")`` (zoom-level summaries where
available).

Usage: gene_rt.py <track.bw> <genes.parquet> <out.parquet> [track_id]
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import pyBigWig

CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX"]
HOUSEKEEPING = ["ACTB", "GAPDH", "MYC", "POLR2A", "EEF1A1", "RPS18",
                "RPL18", "TBP", "PPIA", "B2M", "HPRT1"]
LATE_REF = ["DLG2", "PCDH7", "OLFM3", "ROBO2", "CSMD1", "AFM"]
TSS_WIN = 5000
BIN = 10_000


def tss_signal(bw, chrom, tss):
    ch = bw.chroms()
    sig = np.full(len(chrom), np.nan)
    for i, (c, t) in enumerate(zip(chrom, tss)):
        if c not in ch or not np.isfinite(t):
            continue
        s, e = max(0, int(t) - TSS_WIN), min(int(t) + TSS_WIN, int(ch[c]))
        if e <= s:
            continue
        v = bw.stats(c, s, e, type="mean")[0]
        sig[i] = np.nan if v is None else float(v)
    return sig


def genome_bins(bw):
    ch = bw.chroms()
    out = []
    for c in CHROMS:
        if c in ch:
            nb = max(1, ch[c] // BIN)
            out.append(np.array([np.nan if x is None else float(x)
                                 for x in bw.stats(c, 0, ch[c], nBins=nb, type="mean")]))
    g = np.concatenate(out)
    return g[~np.isnan(g)]


def to_rt(sig, g, is_hk, is_late):
    flip = -1.0 if np.nanmean(sig[is_hk]) < np.nanmean(sig[is_late]) else 1.0
    gs = np.sort(g * flip)
    x = sig * flip
    rt = np.full(x.shape, np.nan)
    ok = ~np.isnan(x)
    rt[ok] = 1 - (np.searchsorted(gs, x[ok], "left") + np.searchsorted(gs, x[ok], "right")) / 2 / len(gs)
    return rt, flip


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("track")
    ap.add_argument("genes")
    ap.add_argument("out")
    ap.add_argument("track_id", nargs="?")
    a = ap.parse_args()

    genes = pd.read_parquet(a.genes).sort_values(["chrom", "start"]).reset_index(drop=True)
    bw = pyBigWig.open(a.track)
    g = genome_bins(bw)
    sig = tss_signal(bw, genes.chrom.values, genes.tss.values)
    bw.close()
    out = genes[["gene_id", "gene_name"]].copy()
    out["signal"] = sig
    out["rt_score"], out["flip"] = to_rt(sig, g, genes.gene_name.isin(HOUSEKEEPING).values,
                                         genes.gene_name.isin(LATE_REF).values)
    out["track"] = a.track_id or Path(a.track).name.split(".")[0]
    out.to_parquet(a.out, index=False)
    print(f"{a.track}: {out.rt_score.notna().sum()} genes with a value; {len(g)} genome bins; flip={out.flip.iat[0]}")


if __name__ == "__main__":
    main()
