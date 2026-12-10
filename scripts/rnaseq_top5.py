"""Flag the top 5% expressed protein-coding genes per cell line from ENCODE RNA-seq.

Per cell line: TPM is averaged over all its gene-quantification files (one per
replicate), per unversioned Ensembl gene ID. The table is restricted to the
protein-coding genes of all_coding.parquet, without the replication-dependent
(RD) histone genes of histones.parquet and the other histone genes of the clusters
(all_coding.parquet column other_histone). A gene is "top 5%" if its mean TPM is at
or above the 95th percentile of that cell line's protein-coding genes without the histone genes.
The RD genes are left out because most of their mRNAs have no poly(A) tail:
they rank high in total (rRNA-depleted) RNA-seq and low in poly(A) RNA-seq, so
with them the set would depend on the library type. The output keeps the
library type (rna_assay) of each cell line.

Usage: rnaseq_top5.py <samples_rnaseq.csv> <tsv_dir> <all_coding.parquet> <histones.parquet> <out.parquet>
"""
import sys
from pathlib import Path

import pandas as pd

import rd_histones

sheet, tsv_dir, coding, histones, out = sys.argv[1:6]
h = pd.read_parquet(histones)
rd_histones.check(h)
rd_ids = set(h.gene_id_unversioned)
pc = pd.read_parquet(coding)
pc_ids = set(pc.gene_id_unversioned[~pc.other_histone]) - rd_ids
s = pd.read_csv(sheet)
# The pipeline can run on a subset of cell lines: keep the files that were fetched.
s = s[[(Path(tsv_dir) / f"{a}.tsv").exists() for a in s.file_accession]]
assert len(s), "no RNA-seq file of the sheet is in tsv_dir"
rows = []
for cell, sub in s.groupby("cell_line", sort=False):
    parts = []
    for acc in sub.file_accession:
        df = pd.read_csv(Path(tsv_dir) / f"{acc}.tsv", sep="\t", low_memory=False)
        cols = {c.lower(): c for c in df.columns}
        tpm = cols.get("tpm") or cols.get("expected_tpm")
        parts.append(df[[cols["gene_id"], tpm]].set_axis(["gene_id", "tpm"], axis=1))
    e = pd.concat(parts, ignore_index=True)
    e["gene_id_unversioned"] = e.gene_id.str.split(".").str[0]
    avg = e.groupby("gene_id_unversioned").tpm.mean().reset_index()
    avg = avg[avg.gene_id_unversioned.isin(pc_ids)].copy()
    avg = avg[avg.tpm >= avg.tpm.quantile(0.95)]
    assert sub.rna_assay.nunique() == 1, f"{cell}: more than one RNA-seq assay"
    rows.append(avg.assign(cell_line=cell, rna_assay=sub.rna_assay.iloc[0]))
top5 = pd.concat(rows, ignore_index=True)[["cell_line", "rna_assay", "gene_id_unversioned", "tpm"]]
top5.to_parquet(out, index=False)
print(f"top-5% rows: {len(top5)}; cell lines: {top5.cell_line.nunique()}")
