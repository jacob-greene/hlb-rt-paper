"""Per-gene S-phase timing score from HeLa EU (EtU) nascent RNA (GSE92250).

Input: a featureCounts table over protein-coding gene bodies (exons + introns) with one column
per run, the samtools idxstats file of each run (for the library size, printed only), and the
sample sheet (run -> time point T1, T2, T3 or async). Each run is scaled to transcripts per
million (TPM): reads / gene-body length (the featureCounts "Length" column: the full span from
gene start to gene end, exons + introns, as nascent EU-RNA reads cover introns), divided by the
sum of that ratio over all protein-coding gene bodies except the 13 mitochondrial genes (MT-*),
times 10^6. The MT-* genes are removed from the denominator and from the output: in these
libraries they hold 24-52% of the summed ratio, with a 2-fold change between libraries, so with
them in the denominator the TPM of every nuclear gene would change with the mitochondrial share.
With E, M, L = TPM in early (T1), mid (T2) and late (T3) S phase:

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
    mt = fc.Geneid.str.split("|", n=1).str[1].str.startswith("MT-")
    print(f"removed {mt.sum()} mitochondrial (MT-*) genes")
    fc = fc[~mt].reset_index(drop=True)
    out = fc[["Geneid", "Length"]].rename(columns={"Geneid": "gene_id", "Length": "length"})
    lib = {}
    for run, tp in runs.items():
        st = pd.read_csv(f"{a.idxstats_dir}/{run}.idxstats", sep="\t", header=None,
                         names=["chrom", "len", "mapped", "unmapped"])
        lib[tp] = st.loc[st.chrom != RDNA, "mapped"].sum()
        out[f"reads_{tp}"] = fc[tp]
        rpk = fc[tp] / fc.Length
        out[f"tpm_{tp}"] = rpk / rpk.sum() * 1e6
    e, m, l = out.tpm_T1, out.tpm_T2, out.tpm_T3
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
