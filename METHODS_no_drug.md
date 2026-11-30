# Methods

**Replication timing of histone genes.** We used all 108 wavelet-smoothed replication-timing (RT) signal tracks (hg19) released by ENCODE (ENCODE Project Consortium 2020): Repli-chip (86 tracks; Ryba et al. 2010), six-fraction Repli-seq (16; Hansen et al. 2010) and early/late Repli-seq (6; Marchal et al. 2018), from 50 cell lines grouped as cancer (11), non-cancer (29) and stem cells (10). Annotations for 20,176 protein-coding genes are from GENCODE v44 lifted to GRCh37 to match ENCODE RNA-seq, and the 66 replication-dependent histone genes. Replication timing values are 1 minus the mid-rank percentile of its signal among the mean signals of consecutive 10 kb bins over chromosomes 1-22 and X (0, earliest; 1, latest). For the replication timing of each gene, we used the mean signal over its transcription start site (TSS) ± 5 kb. The top 5% highly expressed of protein-coding genes were quantified using the mean TPM in ENCODE RNA-seq (RSEM). Sample information is listed in `data/samples_hg19_wavelet.csv` (replication timing tracks), `data/samples_rnaseq.csv` (RNA-seq) and `data/samples_annotation.csv` (gene annotation). Analysis code is available at https://github.com/jacob-greene/hlb-rt-paper.c

## References

- ENCODE Project Consortium. Expanded encyclopaedias of DNA elements in the human and mouse genomes. Nature 583, 699-710 (2020).
- Hansen RS, et al. Sequencing newly replicated DNA reveals widespread plasticity in human replication timing. Proc Natl Acad Sci USA 107, 139-144 (2010).
- Marchal C, et al. Genome-wide analysis of replication timing by next-generation sequencing with E/L Repli-seq. Nat Protoc 13, 819-839 (2018).
- Ryba T, et al. Evolutionarily conserved replication timing profiles predict long-range chromatin interactions and distinguish closely related cell types. Genome Res 20, 761-770 (2010).
