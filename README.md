# Nanopore_Resistome_Pipeline

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Snakemake](https://img.shields.io/badge/snakemake-≥8.0-brightgreen.svg)](https://snakemake.readthedocs.io)

A reproducible Snakemake workflow for Oxford Nanopore long-read metagenomic
analysis with a focus on antimicrobial resistance gene detection. Built from
a production SLURM-orchestrated pipeline originally developed for the
Hematopoietic Cell Transplantation (HCT) gut resistome study at UNC Charlotte.

## What this pipeline does

1. **Read QC** (NanoPlot) — per-sample read length and quality assessment.
2. **Trimming** (chopper) — long-read quality and length filtering.
3. **Host removal** (minimap2 + samtools) — removes human-derived reads using GRCh38.
4. **Taxonomy** (Kraken2 + Bracken + Krona) — community composition.
5. **Assembly** (metaFlye + QUAST) — *de novo* long-read metagenomic assembly with quality filtering.
6. **AMR detection** (AMRFinder+, RGI) — nucleotide- and protein-level AMR gene prediction from assembly.
7. **Summarize** — Python aggregation of per-sample results into tidy gene × sample / taxon × sample tables.

Phase 2 modules (binning → refinement → MAG-level AMR) are documented in
[ROADMAP.md](ROADMAP.md).

## Quick start

```bash
mamba env create -f envs/snakemake.yaml
mamba activate snakemake
snakemake --use-conda --cores 4 --configfile config/config.yaml
```

The repository ships with a smoke-test dataset (10,000 Nanopore reads subsampled
from the Zymo D6300 GridION mock community — see `tests/data/smoke/README.md`)
so the pipeline runs end-to-end on a laptop without real sequencing data.
Real Nanopore data is configured via `config/config.yaml`.

## Provenance

This pipeline is a Snakemake refactor of the long-read variant of
[HCT_Gut_Resistome_Sequence_Processing](https://github.com/asorgen/HCT_Gut_Resistome_Sequence_Processing),
a SLURM-orchestrated bash pipeline designed and implemented for the underlying
HCT gut resistome study. The refactor adds: modern workflow orchestration,
per-rule Conda environments, automated testing, continuous integration, and a
Python analysis layer.

## Methods + design choices

See [METHODS.md](METHODS.md) for tool-choice rationale and the short- vs.
long-read tool swaps made in this refactor.

## Roadmap

See [ROADMAP.md](ROADMAP.md) for planned Phase 2 modules (binning, refinement,
MAG-level AMR detection).

## Author

Alicia A. Sorgen, PhD — Microbiome & computational biology, UNC Charlotte.
