"""Per-gene S-phase timing score from HeLa EU (EtU) nascent RNA (GSE92250).

Input: a featureCounts table over protein-coding gene bodies (exons + introns) with one column
per run, the samtools idxstats file of each run (to remove rDNA reads from the library size),
and the sample sheet (run -> time point T1, T2, T3 or async). Each run is scaled to counts per
million unique non-rDNA reads (CPM). With E, M, L = CPM in early (T1), mid (T2) and late (T3) S phase:

    timing = (M / 2 + L) / (E + M + L)        0 = all signal in early S, 1 = all in late S

Genes with fewer than --min_reads reads over T1 + T2 + T3 get no score (NaN).

Usage: nascent_timing.py <featureCounts.txt> <idxstats_dir> <samples_nascent.csv> <out.csv> [--min_reads 20]
"""
import argparse

import numpy as np
import pandas as pd

RDNA = "rDNA_U13369"


def main():
    ap = argparse.ArgumentParser()
    for a in ("counts", "idxstats_dir", "sheet", "out"):
        ap.add_argument(a)
    ap.add_argument("--min_reads", type=int, default=20)
    a = ap.parse_args()
    runs = dict(pd.read_csv(a.sheet)[["run", "time_point"]].values)
    fc = pd.read_csv(a.counts, sep="\t", comment="#")
    fc = fc.rename(columns={c: runs[r] for c in fc.columns for r in runs if r in c})
    out = fc[["Geneid", "Length"]].rename(columns={"Geneid": "gene_id", "Length": "length"})
    lib = {}
    for run, tp in runs.items():
        st = pd.read_csv(f"{a.idxstats_dir}/{run}.idxstats", sep="\t", header=None,
                         names=["chrom", "len", "mapped", "unmapped"])
        lib[tp] = st.loc[st.chrom != RDNA, "mapped"].sum()
        out[f"reads_{tp}"] = fc[tp]
        out[f"cpm_{tp}"] = fc[tp] / lib[tp] * 1e6
    e, m, l = out.cpm_T1, out.cpm_T2, out.cpm_T3
    tot = e + m + l
    out["timing"] = np.where((out.reads_T1 + out.reads_T2 + out.reads_T3) >= a.min_reads,
                             (m / 2 + l) / tot.where(tot > 0), np.nan)
    gid, name = out.gene_id.str.split("|", n=1, expand=True).T.values
    out.insert(0, "gene_name", name)
    out["gene_id"] = gid
    out.to_csv(a.out, index=False, float_format="%.5g")
    print("library sizes (unique non-rDNA reads):", lib)
    print(f"{out.timing.notna().sum()} of {len(out)} genes scored")


if __name__ == "__main__":
    main()
