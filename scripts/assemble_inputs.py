"""Collect the per-gene RT scores (gene_rt.py) into the tables that analysis.ipynb reads.

Layout of <outdir>/ (the same relative paths as the original analysis):
  aggregated/per_file_rtscore.parquet  one row per (ENCODE track x gene) with an RT score
  genesets/histones.parquet            replication-dependent histone genes
  rnaseq/top5_per_cell.parquet         top-5% expressed protein-coding genes per label (by TPM)
  rnaseq/top5_cpm_per_cell.parquet     the same, ranked by CPM (with --top5_cpm)
  nascent/                             HeLa RT + nascent EU-RNA tables (nascent_rt_eu.py; with --nascent)

Usage: assemble_inputs.py <sheet.csv> <histones.parquet> <top5.parquet> <outdir>
           [--top5_cpm <top5_cpm.parquet>] --encode <gene_rt.parquet> ... [--nascent <dir>]
"""
import argparse
import shutil
from pathlib import Path

import pandas as pd


ap = argparse.ArgumentParser()
ap.add_argument("sheet")
ap.add_argument("histones")
ap.add_argument("top5")
ap.add_argument("outdir")
ap.add_argument("--encode", nargs="+", required=True)
ap.add_argument("--top5_cpm")
ap.add_argument("--nascent")
a = ap.parse_args()
out = Path(a.outdir)
for sub in ("aggregated", "genesets", "rnaseq"):
    (out / sub).mkdir(parents=True, exist_ok=True)

s = pd.read_csv(a.sheet).drop_duplicates("file_accession").set_index("file_accession")
rt = pd.concat([pd.read_parquet(f, columns=["track", "gene_id", "rt_score"]) for f in a.encode], ignore_index=True)
rt = rt.rename(columns={"track": "file_accession"}).dropna(subset=["rt_score"])
for col in ("cell_line", "group", "assay"):
    rt[col] = rt.file_accession.map(s[col])
assert rt.cell_line.notna().all(), "track missing from sample sheet"
rt = rt[["file_accession", "cell_line", "group", "assay", "gene_id", "rt_score"]]
rt.to_parquet(out / "aggregated/per_file_rtscore.parquet", index=False)

shutil.copy(a.histones, out / "genesets/histones.parquet")
shutil.copy(a.top5, out / "rnaseq/top5_per_cell.parquet")
if a.top5_cpm:
    shutil.copy(a.top5_cpm, out / "rnaseq/top5_cpm_per_cell.parquet")
if a.nascent:
    shutil.copytree(a.nascent, out / "nascent")
print(f"{rt.file_accession.nunique()} tracks, {rt.cell_line.nunique()} labels, {len(rt)} rows -> {out}")
