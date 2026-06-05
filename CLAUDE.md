# Nanopore_Resistome_Pipeline — Claude Code Context

## Snakemake Version and Environment

- **Snakemake version**: 9.22.0 (spec: ≥9.0, <10; pinned in `envs/snakemake.yaml`)
- **Conda environment**: `snakemake` — created 2026-06-05, lives in `~/miniforge3/envs/snakemake`
- **SLURM executor**: `snakemake-executor-plugin-slurm` 2.7.1 (pip-installed into the snakemake env)

### First-time setup (if env doesn't exist)

**Note**: `mamba` is broken on this HPC (import error due to conda/mamba version mismatch). Use `conda` instead.

```bash
conda env create -f envs/snakemake.yaml
conda activate snakemake
pip install snakemake-executor-plugin-slurm
```

### Activate before any snakemake command

```bash
source ~/miniforge3/etc/profile.d/conda.sh
conda activate snakemake
```

---

## Running the Pipeline

All commands run from the `Nanopore_Resistome_Pipeline/` directory.

### Dry run (always do this first)

```bash
snakemake --use-conda --conda-frontend conda --dry-run
```

### Local test (smoke dataset, no SLURM)

```bash
snakemake --use-conda --conda-frontend conda --cores 4
```

This uses `config/config.yaml` which points to `config/samples.tsv` (smoke test data) and `tests/data/refs/smoke_host.fa` (synthetic host reference). Safe to run without GRCh38.

### HPC / SLURM production run

```bash
sbatch run_pipeline.sh
```

`run_pipeline.sh` submits a head job that launches Snakemake with `--executor slurm`. Each rule is then submitted as its own SLURM job. See step 5 in the TaskNote for the script contents.

---

## Configuration — Two Files

`config/config.yaml` is the public smoke-test config committed to git. HPC production settings live in `config/config.hpc.yaml` (gitignored — not for public distribution).

| Key | `config.yaml` (smoke/public) | `config.hpc.yaml` (HPC/gitignored) |
|---|---|---|
| `samples` | `config/samples.tsv` | `config/Duke_ONT_Samples.tsv` |
| `host_removal.reference` | `tests/data/refs/smoke_host.fa` | GRCh38.p14.fa (full HPC path — see file) |
| `host_removal.threads` | 4 | 8 |

Snakemake merges configfiles — `config.hpc.yaml` overrides only the keys it specifies. The SLURM wrapper (`run_pipeline.sh`) passes both:

```bash
snakemake --configfile config/config.hpc.yaml ...
```

**Note**: nested dicts like `host_removal` are replaced entirely (no deep merge), so `config.hpc.yaml` must include all `host_removal` keys.

---

## Repository Layout

```
Nanopore_Resistome_Pipeline/
├── Snakefile               # thin orchestrator; delegates to rule modules
├── config/
│   ├── config.yaml         # main config (edit to switch smoke ↔ production)
│   ├── samples.tsv         # smoke-test sample sheet
│   └── Duke_ONT_Samples.tsv  # real HCT samples (14 samples, Duke ONT cohort)
├── rules/
│   ├── common.smk          # pandas sample loading; SAMPLES list; get_fastq()
│   ├── pre_qc.smk          # nanoplot + parse_qc (QC sink rule)
│   ├── trim.smk            # chopper quality/length filter
│   └── host_removal.smk    # minimap2 map-ont → samtools -f 4 → gzip
├── scripts/
│   └── parse_qc.py         # parses NanoStats.txt + counts reads in trimmed/clean FASTQs
├── envs/                   # per-rule conda env specs
│   ├── snakemake.yaml      # Snakemake >=9, <10 — the head environment
│   ├── qc.yaml             # NanoPlot, python
│   ├── trim.yaml           # chopper
│   └── host_removal.yaml   # minimap2, samtools
└── tests/data/             # smoke-test data (synthetic reads + synthetic host ref)
```

---

## Key Design Choices

- **No Porechop**: Duke samples were basecalled with Dorado (≥0.4.1), which strips adapters. Chopper handles quality + length filtering only.
- **Output format**: host_removal writes gzipped FASTQ (`.fastq.gz`) to save storage.
- **rule all targets**: `host_removal_all` + `parse_qc_all` — the pipeline completes when all samples have clean reads and a per-sample QC summary TSV.
- **SLURM resources**: integer minutes for `runtime` (executor plugin format), MB for `mem_mb`.
- **Conda frontend**: always pass `--conda-frontend conda` (not mamba) to avoid solver conflicts on the HPC.

---

## GRCh38 Reference Location (HPC)

```
<project_dir>/HCT_Gut_Resistome_Study/HCT_Gut_Resistome_Sequence_Processing/databases/GRCh38/GRCh38.p14.fa
```

---

## HCT Study Context

This pipeline processes ONT long-read FASTQ files for the HCT Gut Resistome Study (Duke cohort, 14 samples). It is a Snakemake refactor of the bash pipeline at `HCT_Gut_Resistome_Sequence_Processing/`. Output feeds into downstream assembly and AMR annotation steps (not yet in this repo — see the bash pipeline for those modules).
