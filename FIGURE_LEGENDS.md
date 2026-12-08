# Figure legends

Draft legends for every unique figure that the analysis writes.
Figure numbers are provisional.
RT (replication timing) runs from 0 (earliest) to 1 (latest).
RD histone genes are the 67 replication-dependent histone genes in `data/rd_histone_genes.tsv`.
Boxes show the median and the interquartile range (IQR).
Whiskers extend to 1.5 × IQR.
No P value is corrected for multiple testing.

## Main figures

### Figure 1. RD histone genes replicate late in ENCODE cell lines

![RD histone genes against protein-coding genes](figures/section1_histone_vs_coding.png)

**RD histone genes replicate later than other protein-coding genes.**
Each point is the median RT of a gene set in one cell line (n = 24 cell lines with ENCODE RNA-seq).
Gene sets are all protein-coding genes (grey), the top 5% expressed protein-coding genes of that cell line by RNA-seq TPM (blue), and the 67 RD histone genes (red).
Grey lines join the values of one cell line.
Comparison against the RD histone genes uses a two-sided Wilcoxon signed-rank test, paired by cell line, showing they replicate later in 24 of 24 lines against both sets.

### Figure 2. RT of each RD histone cluster in ENCODE cell lines

![RD histone genes by cluster](figures/section1_histone_vs_coding_by_cluster.png)

**HIST1, HIST2 and HIST4 replicate later than protein-coding genes in most cell lines.**
Data and tests as in Figure 1 (n = 24 cell lines), with the RD histone genes split by cluster: HIST1 (major cluster, 52 genes), HIST2 (minor cluster, 11 genes), HIST3 (3 genes) and HIST4 (1 gene).
Shown above each cluster are the Wilcoxon P-values against all protein-coding genes (PC) and against the top 5% expressed genes.

### Figure 3. RT of each RD histone cluster across 50 ENCODE cell lines

![RD histone clusters by cell-line group](figures/section2_histone_clusters.png)

** The major histone cluster (HIST1) replicates late in S-phase.**
(A) Median RT of the genes of each cluster in each of 50 ENCODE cell lines. Points are cell lines.
(B) The same values as (A) split by cell-line group: cancer (n = 11), non-cancer (n = 29) and stem (n = 10).
The lower dotted line is the median over cell lines of the median RT of all protein-coding genes (0.23).

### Figure 4. HeLa RT and nascent RNA timing at HIST1 and HIST2

![HeLa RT and nascent EU-RNA timing at HIST1 and HIST2](figures/section3_hela_rt_eu_hist12.png)

**RD histone genes are transcribed earlier in S phase than matched genes in HeLa cells.**
(A, C) HeLa-S3 replication timing (left axis) at the major (HIST1) and minor (HIST2) histone clusters show as a black line over the chromosome.
Points show the nascent RNA timing of each gene (right axis) for the RD histone (red) and other protein-coding genes (grey).
(B, D) Nascent timing of the RD histone genes and of up to 5 expression- and replication timing-matched control genes each compared using a two-sided matched-set permutation test.

### Figure 5. Nascent RNA of RD histone genes across S phase in HeLa cells

![Fraction of nascent RNA in early, mid and late S phase](figures/hela_histone_nascent_fraction.png)

**Most nascent RNA from RD histone genes is made in early S phase.**
Each thin line is one RD histone gene with its expression in each S-phase timepoints shown as a fraction of the total (early + mid + late).
(A-C) all RD histone genes (n = 59), HIST1 (n = 45) and HIST2 (n = 11). S-phase timepoints are compared using the two-sided Wilcoxon signed-rank test on the TPM for early vs mid and mid vs late.
The median expression is shown as a bold line with a 95% confidence interval. The median of all other expressed genes (n = 13,230) is shown as a dashed line.

### Figure 6. Nascent RNA timing of RD histone genes against matched genes in HeLa cells

![Transcription timing against matched genes](figures/hela_matched_transcription_timing.png)

**RD histone genes are transcribed earlier than genes matched with similar expression or replication timing.**
Nascent RNA timing of 59 RD histone genes and of 3 matched controls per gene.
Controls are matched on TPM, on HeLa-S3 replication timing, or on both (nearest neighbour on percentile ranks, without replacement) and compared using the two-sided Mann-Whitney U test.

### Figure 7. HeLa RT of RD histone genes against matched genes

![Replication timing against matched genes](figures/hela_matched_replication_timing.png)

**RD histone genes replicate near mid S phase, later than genes matched for expression or transcription timing.**
HeLa-S3 replication timing of 59 RD histone genes and of 3 matched controls per gene.
Controls are matched on TPM, on nascent transcription timing and compared using the two-sided Mann-Whitney U test.
