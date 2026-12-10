"""The replication-dependent (RD) histone gene list of the paper: data/rd_histone_genes.bed.

66 RefSeq transcripts, one per gene, with a header line. Columns: chr, transcript_start,
transcript_end, transcript_id (RefSeq), length, strand, transcript (HGNC symbol), group
(<chrom>_<cluster>, cluster HIST1-HIST4) and GM12878 (not used). hg19; the start uses the same
convention as the GENCODE GTF start (build_genesets.py keeps it as is).

build_genesets.py takes the gene set, the coordinates and the clusters from this file.
Every script that reads histones.parquet calls check(), so all figures use this one list.
"""
from pathlib import Path

import numpy as np
import pandas as pd

LIST = Path(__file__).resolve().parents[1] / "data" / "rd_histone_genes.bed"

# GENCODE v44 GRCh37-lift gene names of listed genes that differ from the HGNC symbol of the list.
GENCODE_NAME = {"H4C2": "HIST1H4B", "H2AC18": "HIST2H2AA3", "H2AW": "H2AC25", "H2BU1": "H2BC26",
                "H4-16": "H4C16"}


def load():
    """The list as gene_name, transcript_id, chrom, start, end, strand, tss, cluster."""
    b = pd.read_csv(LIST, sep="\t")
    return pd.DataFrame({
        "gene_name": b.transcript, "transcript_id": b.transcript_id, "chrom": b.chr,
        "start": b.transcript_start, "end": b.transcript_end, "strand": b.strand,
        "tss": np.where(b.strand == "+", b.transcript_start, b.transcript_end),
        "cluster": b.group.str.split("_").str[1]})


def check(histones):
    """Stop if a histones table (histones.parquet) is not the committed list: same genes, same clusters."""
    rd = load()
    ref = dict(zip(rd.gene_name, rd.cluster))
    got = dict(zip(histones.gene_name.astype(str), histones.histone_cluster.astype(str)))
    if len(histones) != len(ref) or got != ref:
        extra, missing = sorted(set(got) - set(ref)), sorted(set(ref) - set(got))
        raise SystemExit(f"histone gene set differs from {LIST.name}: extra {extra}, missing {missing}"
                         " (or a cluster label differs)")
