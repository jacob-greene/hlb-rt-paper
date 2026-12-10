# Replication timing of the replication-dependent histone genes 

We show that unlike the most highly expressed genes, the replication-dependent (RD) histone genes replicate late in S-phase, after other genes and much of the genome consistently across ENCODE cell lines:

![Results](figures/section1_histone_vs_coding.png)

In HeLa cells, nascent EU-RNA from the HIST1 and HIST2 histone genes peaks earlier in S phase than that of genes matched for nascent RNA level and replication timing:

![HeLa replication timing and nascent RNA timing](figures/section2_hela_rt_eu_hist12.png)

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

The pipeline downloads all inputs, then runs the analysis notebook. Notebook section 1 makes figures 1 and 2, section 2 makes figure 3, and section 3 makes figures 4-6 (see `FIGURE_LEGENDS.md`).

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
| `--nascent` | `true` | Run the nascent EU-RNA steps and sections 2 and 3 |
| `--nascent_env` | `../.nascent-env` | Conda environment from `env/nascent.yml` |
| `--nascent_reads` | `0` (all) | Align only the first N reads per run, for a quick test (use a separate `--cache_dir`) |

This downloads about 3.6 GB (108 ENCODE tracks, 104 RNA-seq tables, 1 GTF and 96 UW fraction bigWigs), plus 19 GB for the nascent EU-RNA steps (4 GSE92250 runs and the hg19 genome).

The figures use the 51 RT tracks of the 24 cell lines with ENCODE RNA-seq. The pipeline also downloads and scores the other 57 RT tracks. Only the UW track QC uses some of them (7 of the 16 UW tracks).

The nascent EU-RNA steps are slow. The colour-space Bowtie index takes about 3 h, and each alignment takes up to 16 h on 8 CPUs. The index and the BAMs are kept in `--cache_dir`, so later runs reuse them.

To run the notebook on the pipeline outputs use:

```bash
RT_DATA=run/results/notebook_inputs RT_FIGDIR=figures .venv/bin/jupyter nbconvert --to notebook --execute --inplace analysis.ipynb
```

