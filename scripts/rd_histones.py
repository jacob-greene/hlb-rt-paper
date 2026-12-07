"""The replication-dependent (RD) histone gene list of the paper: data/rd_histone_genes.tsv.

build_genesets.py derives the list from the GENCODE annotation (symbol pattern + cluster window).
Every script that reads histones.parquet calls check(), so all figures use this one list.
Columns of the file: gene_id (Ensembl, unversioned), gencode_symbol (name in the GENCODE v44 GRCh37
lift, as printed in the figures), hgnc_symbol (current HGNC), legacy_symbol (pre-2020 HIST name),
cluster (HIST1-HIST4), chrom, start, end, strand, tss (hg19; start is 1-based as in the GTF).
"""
from pathlib import Path

import pandas as pd

LIST = Path(__file__).resolve().parents[1] / "data" / "rd_histone_genes.tsv"


def load():
    return pd.read_csv(LIST, sep="\t")


def check(histones):
    """Stop if a histones table (histones.parquet) is not the committed list: same genes, same clusters."""
    ref = load().set_index("gene_id").cluster
    got = histones.assign(g=histones.gene_id_unversioned.astype(str)).set_index("g").histone_cluster
    if len(got) != len(ref) or not got.sort_index().equals(ref.sort_index().rename(got.name)):
        extra, missing = sorted(set(got.index) - set(ref.index)), sorted(set(ref.index) - set(got.index))
        raise SystemExit(f"histone gene set differs from {LIST.name}: extra {extra}, missing {missing}"
                         " (or a cluster label differs)")
