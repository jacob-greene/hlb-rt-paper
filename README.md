# Replication timing of the replication-dependent histone genes 

We show that unlike the most highly expressed genes, the replication-dependent (RD) histone genes replicate late in S-phase, after other genes and much of the genome consistently across ENCODE cell lines:

![Results](figures/section1_histone_vs_coding.png)

In HeLa cells, nascent EU-RNA from the HIST1 and HIST2 histone genes peaks earlier in S phase than that of genes matched for nascent RNA level and replication timing:

![HeLa replication timing and nascent RNA timing](figures/section3_hela_rt_eu_hist12.png)

## Analysis pipeline

All data is publicly available, mostly at [www.encodeproject.org](https://www.encodeproject.org)

![Pipeline](docs/pipeline.png)

## Run

Requirements: [Nextflow](https://www.nextflow.io) ≥ 24.10, [uv](https://docs.astral.sh/uv/), [micromamba](https://mamba.readthedocs.io) (or conda), `curl`, `unzip` and internet access.

```bash
uv sync                                   # pinned Python environment in .venv
micromamba create -p .nascent-env -f env/nascent.yml   # bowtie 1.1.2, samtools, featureCounts
mkdir run && cd run
nextflow run ../pipeline/main.nf -profile local
```

The pipeline downloads all inputs, then runs the analysis notebook.

## Analysis

See [`analysis.ipynb`](analysis.ipynb). To open the notebook interactively, set `RT_DATA=run/results/notebook_inputs`.

## Histone gene list

[`data/rd_histone_genes.tsv`](data/rd_histone_genes.tsv) holds the 67 replication-dependent (RD) histone genes used in every figure: 52 in HIST1, 11 in HIST2, 3 in HIST3 and 1 in HIST4.

| Column | Content |
|---|---|
| `gene_id` | Ensembl gene ID, without version |
| `gencode_symbol` | Symbol in GENCODE v44 lifted to GRCh37, as shown in the figures |
| `hgnc_symbol` | Current HGNC symbol |
| `legacy_symbol` | HGNC symbol before 2020 (`HIST1H2AA` etc.): GENCODE v19 name of the same gene ID, or of the overlapping v19 gene of the same strand and histone type |
| `cluster` | Histone cluster: HIST1 (chr6), HIST2 (chr1), HIST3 (chr1), HIST4 (chr12) |
| `chrom`, `start`, `end`, `strand`, `tss` | hg19 gene coordinates from GENCODE v44 lifted to GRCh37 (1-based start) |

`scripts/build_genesets.py` makes the list from the annotation (symbol pattern and cluster window) and stops if the result differs from this file. Every script that reads the histone gene set, and the notebook, checks it against this file (`scripts/rd_histones.py`). HeLa figures show the 59 RD genes with a nascent timing value (at least 20 reads); section 3 shows the 45 HIST1 and 11 HIST2 genes of these.

## Run options

On a Slurm cluster, run Nextflow itself inside a batch job and use the `slurm` profile with a params file:

```yaml
# params.yaml
slurm_queue: my-partition               # partition
slurm_options: "--exclude=node1,node2"  # any extra sbatch options
```

```bash
nextflow run ../pipeline/main.nf -profile slurm -params-file params.yaml
```

Set `slurm_options` in the params file:

| Parameter | Default | Meaning |
|---|---|---|
| `--outdir` | `results` | Output folder |
| `--cache_dir` | `cache` | Downloaded inputs, reused by later runs |
| `--cell_lines` | `all` | Comma-separated ENCODE labels, for a quick test |
| `--qc` | `true` | Run the UW track QC |
| `--python` | `../.venv/bin/python` | Python of the uv environment |
| `--nascent` | `true` | Run the nascent EU-RNA steps and section 3 |
| `--nascent_env` | `../.nascent-env` | Conda environment from `env/nascent.yml` |
| `--nascent_reads` | `0` (all) | Align only the first N reads per run, for a quick test (use a separate `--cache_dir`) |

This downloads about 3.6 GB (108 ENCODE tracks, 104 RNA-seq tables, 1 GTF and 96 UW fraction bigWigs), plus 19 GB for the nascent EU-RNA steps (4 GSE92250 runs and the hg19 genome).

The nascent EU-RNA steps are slow. The colour-space Bowtie index takes about 3 h, and each alignment takes up to 16 h on 8 CPUs. The index and the BAMs are kept in `--cache_dir`, so later runs reuse them.

To run the notebook on the pipeline outputs use:

```bash
RT_DATA=run/results/notebook_inputs RT_FIGDIR=figures .venv/bin/jupyter nbconvert --to notebook --execute --inplace analysis.ipynb
```

