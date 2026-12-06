# Nanopore_Resistome_Pipeline

[![CI](https://github.com/asorgen/Nanopore_Resistome_Pipeline/actions/workflows/ci.yml/badge.svg)](https://github.com/asorgen/Nanopore_Resistome_Pipeline/actions/workflows/ci.yml)
[![Snakemake](https://img.shields.io/badge/snakemake-≥9.0-brightgreen.svg)](https://snakemake.readthedocs.io)

A reproducible Snakemake workflow for Oxford Nanopore long-read metagenomics,
focused on detecting antimicrobial resistance genes (ARGs) in the gut
microbiome. It takes raw ONT FASTQ files and produces tidy gene × sample and
taxon × sample tables plus summary figures — read QC, trimming, host removal,
taxonomic classification, metagenome assembly, and AMR gene calling by two
independent tools at two levels of representation.

It runs end-to-end on a laptop against the committed smoke-test dataset, and
scales to a SLURM cluster unchanged. Every stage is pinned to its own Conda
environment, with lock files recording the exact versions used for the real
results.

```bash
conda env create -f envs/snakemake.yaml
conda activate snakemake
snakemake --use-conda --conda-frontend conda --cores 4
```

That command runs the full pipeline on the bundled 10,000-read mock-community
dataset — no real sequencing data, reference databases, or HPC access needed.

This is a Snakemake refactor of a SLURM-orchestrated bash pipeline built for
the Hematopoietic Cell Transplantation (HCT) gut resistome study at UNC
Charlotte, and has been run on that study's real Duke ONT cohort.

## What this pipeline does

1. **Read QC** (NanoPlot) — per-sample read length and quality assessment.
2. **Trimming** (chopper) — long-read quality and length filtering.
3. **Host removal** (minimap2 + samtools) — removes human-derived reads using GRCh38.
4. **Taxonomy** (Kraken2 + Bracken + Krona) — community composition, at read *and* assembly level.
5. **Assembly** (metaFlye + QUAST) — *de novo* long-read metagenomic assembly with quality filtering.
6. **AMR detection** (AMRFinder+, RGI) — nucleotide- and protein-level ARG prediction from the assembly, with a cross-tool disagreement report.
7. **Summarize** — Python aggregation of per-sample results into tidy gene × sample / taxon × sample tables and figures.

It deliberately stops there: no polishing, no MAG-level resolution, no
statistical analysis. See the "What this pipeline does NOT do" section of
[METHODS.md](METHODS.md) for the full scope boundary, and
[ROADMAP.md](ROADMAP.md) for what Phase 2 would add.

### Example output

The smoke-test dataset is 10,000 reads from the ZymoBIOMICS D6300 mock community, which has a known composition (8 bacteria, 2 yeasts). On it, the pipeline detects all 10 organisms, with about 85% of reads assigned to them, and recovers two circular plasmid-like contigs, one of which carries the aminoglycoside resistance gene *aadD1*, called by both AMRFinder+ and RGI.

[`notebooks/01_walkthrough.ipynb`](notebooks/01_walkthrough.ipynb) walks through each stage on these outputs (pre-rendered as [`01_walkthrough.html`](notebooks/01_walkthrough.html)). It reads the per-sample result files copied into `examples/smoke_test/`, so it runs in seconds with no databases: `conda env create -f envs/notebook.yaml`, then open the notebook.

![Top species, Zymo D6300 smoke test](examples/smoke_test/figures/smoke_taxonomy.png)
![metaFlye contigs, Zymo D6300 smoke test](examples/smoke_test/figures/smoke_assembly_contigs.png)

## Running on your own data

`config/config.yaml` is the committed smoke-test configuration. To run real
data, point `samples` at your own sample sheet and supply the real reference
paths (GRCh38 for host removal, a Kraken2 database for taxonomy). Cluster and
site-specific settings belong in a second config file layered on top:

```bash
snakemake --executor slurm --use-conda --conda-frontend conda \
          --configfile config/config.hpc.yaml --jobs 14
```

`run_pipeline.sh` wraps that invocation for the HCT deployment. Note that
Snakemake replaces nested config blocks wholesale rather than deep-merging
them, so an override block must list every key in that block.

## Environments

`envs/*.yaml` declares each stage's tools with minimum versions — that is what
Snakemake installs from. `envs/*.lock.yaml` records the exact resolved versions
from the environments that produced this project's real results, as a
reproducibility receipt. Both are committed; see
[CONTRIBUTING.md](CONTRIBUTING.md) for how to regenerate a lock file.

## Documentation

| File | Contents |
|---|---|
| [METHODS.md](METHODS.md) | Why each tool was chosen, the short → long-read swaps, known limitations, and what the pipeline does not do |
| [ROADMAP.md](ROADMAP.md) | Phase 2 (binning → MAG-level AMR) and open questions |
| [CONTRIBUTING.md](CONTRIBUTING.md) | How to add a rule, run the tests, regenerate lock files |
| `CLAUDE.md` | Operational notes — SLURM debugging, resource tuning, HPC paths |

## Tests

```bash
pytest -v                                          # Python aggregation layer
snakemake --use-conda --conda-frontend conda -n    # DAG builds and resolves
```

## Provenance

This pipeline is a Snakemake refactor of the long-read variant of
[HCT_Gut_Resistome_Sequence_Processing](https://github.com/asorgen/HCT_Gut_Resistome_Sequence_Processing),
a SLURM-orchestrated bash pipeline designed and implemented for the underlying
HCT gut resistome study. The refactor adds workflow orchestration and automatic
dependency resolution, per-rule Conda environments with lock files, a tested
Python analysis layer, and a smoke-test dataset that makes the whole thing
runnable without access to the original data.

## Author

Alicia A. Sorgen, PhD — Microbiome & computational biology, UNC Charlotte.