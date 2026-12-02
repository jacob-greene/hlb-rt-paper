"""Protein-coding gene bodies (exons + introns) as a featureCounts SAF file.

GeneID is "<gene_id>|<gene_name>". Start is 1-based (SAF); the parquet start is 0-based.

Usage: coding_saf.py <all_coding.parquet> <out.saf>
"""
import sys

import pandas as pd

g = pd.read_parquet(sys.argv[1])
saf = pd.DataFrame({"GeneID": g.gene_id + "|" + g.gene_name, "Chr": g.chrom, "Start": g.start + 1,
                    "End": g.end, "Strand": g.strand})
saf.to_csv(sys.argv[2], sep="\t", index=False)
print(f"{len(saf)} genes -> {sys.argv[2]}")
