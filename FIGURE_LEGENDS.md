# Figure legends

## Figure 1. RD histone genes replicate late in ENCODE cell lines

![RD histone genes against protein-coding genes](figures/section1_histone_vs_coding.png)

**RD histone genes replicate later than other protein-coding genes.**
Each point is the median replication timing of a gene set in one cell line (n = 24 cell lines with ENCODE RNA-seq).
Gene sets are all protein-coding genes (gray), the top 5% expressed protein-coding genes of that cell line by RNA-seq TPM (blue), and the 66 RD histone genes (red).
Gray lines join the values of one cell line.
Comparison against the RD histone genes uses a two-sided Wilcoxon signed-rank test, paired by cell line, showing they replicate later in 24 of 24 lines against both sets.

## Figure 2. RT of each RD histone cluster in ENCODE cell lines

![RD histone genes by cluster](figures/section1_histone_vs_coding_by_cluster.png)

**HIST1, HIST2 and HIST4 replicate later than protein-coding genes in most cell lines.**
Data and tests as in Figure 1 (n = 24 cell lines), with the RD histone genes split by cluster: HIST1 (major cluster, 52 genes), HIST2 (minor cluster, 10 genes), HIST3 (3 genes) and HIST4 (1 gene).
Shown above each cluster are the Wilcoxon P-values against all protein-coding genes (PC) and against the top 5% expressed genes.

## Figure 3. HeLa RT and nascent RNA timing at HIST1 and HIST2

![HeLa RT and nascent EU-RNA timing at HIST1 and HIST2](figures/section2_hela_rt_eu_hist12.png)

**RD histone genes are transcribed earlier in S phase than matched genes in HeLa cells.**
(A, C) HeLa-S3 replication timing (left axis) at the major (HIST1) and minor (HIST2) histone clusters is shown as a black line over the chromosome.
Points show the nascent RNA timing of each gene (right axis) for the RD histone (red) and other protein-coding genes (gray).
(B, D) Nascent timing of the RD histone genes and of their control genes: 3 per RD gene, matched on TPM and HeLa-S3 replication timing (nearest neighbor on percentile ranks, without replacement; HIST1, 45 RD genes and 135 controls; HIST2, 10 and 30). These are the controls matched on both TPM and RT in Figure 5. RD genes and controls are compared using the two-sided Mann-Whitney U test.

## Figure 4. Nascent RNA of RD histone genes across S phase in HeLa cells

![Fraction of nascent RNA in early, mid and late S phase](figures/hela_histone_nascent_fraction.png)

**Most nascent RNA from RD histone genes is made in early S phase.**
Each thin line is one RD histone gene, with its expression at each S-phase time point shown as a fraction of the total (early + mid + late).
(A-C) all RD histone genes with a nascent RNA timing score (n = 58 of 66), HIST1 (n = 45) and HIST2 (n = 10).
The median fraction is shown as a bold line with a 95% bootstrap confidence interval. The median of the control-pool genes (all other scored protein-coding genes except 3 other cluster histone genes that are not in the RD list and 5 replication-independent histone variants; n = 13,230) is shown as a dashed line.

## Figure 5. Nascent RNA timing of RD histone genes against matched genes in HeLa cells

![Transcription timing against matched genes](figures/hela_matched_transcription_timing.png)

**RD histone genes are transcribed earlier than genes matched with similar expression or replication timing.**
Nascent RNA timing of the 58 RD histone genes with a nascent RNA timing score and of 3 matched controls per gene (174 per control group).
Controls are matched on TPM, on HeLa-S3 replication timing, or on both (nearest neighbor on percentile ranks, without replacement) and compared using the two-sided Mann-Whitney U test.

## Figure 6. HeLa RT of RD histone genes against matched genes

![Replication timing against matched genes](figures/hela_matched_replication_timing.png)

**RD histone genes replicate near mid S phase, later than genes matched for expression or transcription timing.**
HeLa-S3 replication timing of the 58 RD histone genes with a nascent RNA timing score and of 3 matched controls per gene (174 per control group).
Controls are matched on TPM, on nascent transcription timing, or on both (nearest neighbor on percentile ranks, without replacement) and compared using the two-sided Mann-Whitney U test.
The distance from mid S phase (|RT - 0.5|) of the RD histone genes is smaller than that of each control group (two-sided Mann-Whitney U test; P < 1e-19 for each group; values in `figures/hela_matched_replication_timing_stats.csv`).
