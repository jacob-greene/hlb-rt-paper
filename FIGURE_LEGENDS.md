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
Sets: all protein-coding genes (grey), the top 5% expressed protein-coding genes of that cell line by RNA-seq TPM (blue), and the 67 RD histone genes (red).
Grey lines join the values of one cell line.
P: two-sided Wilcoxon signed-rank test, paired by cell line; RD histone genes were later in 24 of 24 lines against both sets (P = 1.2 × 10⁻⁷).

*Source:* `analysis.ipynb`, section 1. Values and tests: `figures/section1_histone_vs_coding_values.csv`, `figures/section1_histone_vs_coding_stats.csv`.

### Figure 2. RT of each RD histone cluster in ENCODE cell lines

![RD histone genes by cluster](figures/section1_histone_vs_coding_by_cluster.png)

**HIST1, HIST2 and HIST4 replicate later than protein-coding genes in most cell lines.**
Data and tests as in Figure 1 (n = 24 cell lines), with the RD histone genes split by cluster: HIST1 (52 genes), HIST2 (11), HIST3 (3) and HIST4 (1).
Text above each cluster gives the Wilcoxon P against all protein-coding genes (PC) and against the top 5% expressed genes.
HIST3 did not differ from all protein-coding genes (P = 0.53).

*Source:* `analysis.ipynb`, section 1. Values and tests: `figures/section1_histone_vs_coding_by_cluster_values.csv`, `figures/section1_histone_vs_coding_by_cluster_stats.csv`.

### Figure 3. RT of each RD histone cluster across 50 ENCODE cell lines

![RD histone clusters by cell-line group](figures/section2_histone_clusters.png)

**HIST1 is the latest-replicating RD histone cluster.**
(A) Median RT of the genes of each cluster in each of 50 ENCODE cell lines; points are cell lines.
(B) The same values split by cell-line group: cancer (n = 11), non-cancer (n = 29) and stem (n = 10).
The lower dotted line is the median over cell lines of the median RT of all protein-coding genes (0.23).
No statistical test is shown.

*Source:* `analysis.ipynb`, section 2. Values: `figures/section2_histone_clusters_values.csv`.

### Figure 4. HeLa RT and nascent RNA timing at HIST1 and HIST2

![HeLa RT and nascent EU-RNA timing at HIST1 and HIST2](figures/section3_hela_rt_eu_hist12.png)

**In HeLa cells, RD histone genes are transcribed earlier in S phase than matched genes.**
(A, C) HeLa-S3 RT along the HIST1 window (chr6:23,000,000-33,000,000) and the HIST2 window (10 Mb centred on the cluster); black line, left axis.
Points show the nascent EU-RNA timing of each gene (right axis): RD histone genes (red) and other protein-coding genes in the window (grey).
Nascent timing = (M/2 + L)/(E + M + L), where E, M and L are the TPM in the early, mid and late S-phase libraries; genes with at least 20 reads.
(B, D) Nascent timing of the RD histone genes and of up to 5 TPM + RT matched control genes each (|Δ log10 TPM| ≤ 0.1 and |Δ RT| ≤ 0.1).
P: two-sided matched-set permutation test (20,000 draws): HIST1, P < 5 × 10⁻⁵; HIST2, P = 0.0014.

*Source:* `analysis.ipynb`, section 3 (tables from `scripts/nascent_rt_eu.py`). Values and tests: `figures/section3_hela_rt_eu_hist12_values.csv`, `figures/section3_hela_rt_eu_hist12_stats.csv`.
Single-panel files of the same plots: [HIST1 locus](figures/section3_hela_rt_eu_hist1_locus.png), [HIST1 box](figures/section3_hela_rt_eu_hist1_box.png), [HIST2 locus](figures/section3_hela_rt_eu_hist2_locus.png), [HIST2 box](figures/section3_hela_rt_eu_hist2_box.png).

[check: the test uses only RD genes with at least one control inside the calipers: 22 of 45 HIST1 genes and 10 of 11 HIST2 genes (`n_rd_matched` in the stats CSV). The box still shows all RD genes.]

### Figure 5. Nascent RNA of RD histone genes across S phase in HeLa cells

![Fraction of nascent RNA in early, mid and late S phase](figures/hela_histone_nascent_fraction.png)

**Most nascent RNA from RD histone genes is made in early S phase.**
Each thin line is one gene: its TPM in each S-phase library as a fraction of E + M + L (colour = cluster).
Panels: all RD histone genes (n = 59), HIST1 (n = 45) and HIST2 (n = 11).
Bold line: median with a 95% bootstrap confidence interval (2,000 resamples); dashed line: median of all expressed non-histone genes (n = 13,230).
P: two-sided Wilcoxon signed-rank test on the TPM, early vs mid and mid vs late.

*Source:* `analysis.ipynb`, section 4a (gene table `hela_genes.csv` from `scripts/nascent_rt_eu.py`). Values and tests: `figures/hela_histone_nascent_fraction_values.csv`, `figures/hela_histone_nascent_fraction_summary.csv`, `figures/hela_histone_nascent_fraction_stats.csv`.

### Figure 6. Nascent RNA timing of RD histone genes against matched genes in HeLa cells

![Transcription timing against matched genes](figures/hela_matched_transcription_timing.png)

**RD histone genes are transcribed earlier than genes matched for expression or RT.**
Nascent EU-RNA timing of 59 RD histone genes and of 3 matched controls per gene (n = 177 per group).
Controls are matched on TPM, on HeLa-S3 RT, or on both (nearest neighbour on percentile ranks, without replacement).
P: two-sided Mann-Whitney U test against each control group (P = 9.9 × 10⁻²⁴, 1.6 × 10⁻¹⁷ and 7.5 × 10⁻²²).
RD genes are clustered in the genome, so a gene-level P overstates the evidence.

*Source:* `analysis.ipynb`, section 4b (gene table `hela_genes.csv` from `scripts/nascent_rt_eu.py`). Values and tests: `figures/hela_matched_transcription_timing_values.csv`, `figures/hela_matched_transcription_timing_stats.csv`.

### Figure 7. HeLa RT of RD histone genes against matched genes

![Replication timing against matched genes](figures/hela_matched_replication_timing.png)

**RD histone genes replicate near mid S phase, later than genes matched for expression or transcription timing.**
HeLa-S3 RT of 59 RD histone genes (median 0.49) and of 3 matched controls per gene (n = 177 per group).
Controls are matched on TPM, on nascent transcription timing, or on both, as in Figure 6.
P: two-sided Mann-Whitney U test against each control group (P = 5.1 × 10⁻²⁵, 9.3 × 10⁻¹² and 1.2 × 10⁻¹⁶).
RD genes are clustered in the genome, so a gene-level P overstates the evidence.

*Source:* `analysis.ipynb`, section 4c (gene table `hela_genes.csv` from `scripts/nascent_rt_eu.py`). Values and tests: `figures/hela_matched_replication_timing_values.csv`, `figures/hela_matched_replication_timing_stats.csv`.

## Supplementary figures

### Figure S1. Rebuilt UW Repli-seq tracks against the ENCODE tracks

![Correlation of ENCODE and rebuilt tracks](figures/qc/track_correlation.png)

**Each rebuilt track matches its own ENCODE track.**
Pearson r between each ENCODE wavelet-smoothed UW Repli-seq track (rows) and each track rebuilt from the six fraction signals (columns), over 10 kb bins on chromosomes 1-22 and X (16 tracks).
The diagonal (same track) ranges from r = 0.996 to 0.998.

*Source:* `scripts/qc_tracks.py`. Values: `figures/qc/track_correlation.csv`, `figures/qc/track_correlation_pairs.csv`.

### Figure S2. GM12878: ENCODE track and rebuilt track

![GM12878 ENCODE and rebuilt tracks](figures/qc/gm12878_track.png)

**The rebuilt GM12878 track follows the ENCODE track.**
Left: RT signal along chromosome 1 (top) and chr1:100-120 Mb (bottom); ENCODE track ENCFF001GOE (blue) and rebuilt track × 100 (red, dashed).
Right: all 10 kb bins on chromosomes 1-22 and X (n = 284,341; Pearson r = 0.9978); red line, y = x.

*Source:* `scripts/qc_tracks.py`.

[check: the committed PNG names the rebuild script `reprocess_uw.py`; the code now names it `wavelet_rt.py`.]
