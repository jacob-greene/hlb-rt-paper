# hlb-rt-paper

Replication timing of the replication-dependent histone genes 

We show that unlike the most highly expressed genes, the replication-dependent (RD) histone genes replicate late in S-phase and after most of the genome consistently across ENCODE cell lines. The late DNA replication of 66 the RD-dependent histone genes is most pronounced in normal and stem cells and slightly earlier in cancer cell lines:

![Results](figures/section1_histone_vs_coding.png)

## Analysis pipeline

All data is publicly available, mostly at [www.encodeproject.org](https://www.encodeproject.org)

![Pipeline](docs/pipeline.png)

## Run

Requirements: [Nextflow](https://www.nextflow.io) ≥ 24.10, [uv](https://docs.astral.sh/uv/), `curl`, `unzip` and internet access.

```bash
uv sync                                   # pinned Python environment in .venv
mkdir run && cd run
nextflow run ../pipeline/main.nf -profile local
```

The pipeline downloads all inputs, then runs the analysis notebook.

## Analysis

[`analysis.ipynb`](analysis.ipynb) generates plots. To open the notebook interactively, set `RT_DATA=run/results/notebook_inputs`.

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

This downloads about 3.6 GB (108 ENCODE tracks, 104 RNA-seq tables, 1 GTF and 96 UW fraction bigWigs).

To run the notebook on the pipeline outputs use:

```bash
RT_DATA=run/results/notebook_inputs RT_FIGDIR=figures .venv/bin/jupyter nbconvert --to notebook --execute --inplace analysis.ipynb
```

