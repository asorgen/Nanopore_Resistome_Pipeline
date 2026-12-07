# Roadmap

Phase 1 (read QC → trimming → host removal → taxonomy → assembly → AMR
detection → aggregation) is implemented and has been run end-to-end on real
Oxford Nanopore data. This document tracks what is deliberately *not* built
yet, and the open questions that would need resolving first.

## Phase 1 — implemented

- [x] Read QC (NanoPlot) and per-sample QC summary
- [x] Quality/length trimming (chopper)
- [x] Host removal (minimap2 + samtools)
- [x] Taxonomic classification (Kraken2 + Bracken + Krona), read- and assembly-level
- [x] Metagenome assembly (metaFlye) with QUAST evaluation and contig-length filtering
- [x] AMR detection at nucleotide and protein level (AMRFinder+ and RGI)
- [x] Python aggregation layer: gene × sample and taxon × sample matrices, portfolio figures
- [x] Per-rule Conda environments with committed lock files
- [x] Unit tests for the aggregation layer (`pytest`)

## Phase 2 — binning to MAG-level AMR

The natural extension: move from contig-level to genome-level resolution, so
an AMR call can be attributed to a specific recovered organism rather than to
an anonymous contig. This is the single change that would most increase the
biological value of the output for the HCT study, where "which organism is
carrying the resistance gene" is the question of interest.

- [ ] **Binning** — cluster contigs into candidate genome bins (MetaBAT2 or
      SemiBin2; SemiBin2 has a long-read-aware model, which matters here).
      Requires a read-to-assembly mapping step (minimap2) to generate the
      coverage/depth profile binners consume.
- [ ] **Bin refinement** — reconcile bins from multiple binners and drop
      contaminated bins (DAS Tool, or metaWRAP's bin_refinement as the short-read
      pipeline used). Report CheckM2 completeness/contamination per bin.
- [ ] **Bin classification** — assign taxonomy to each retained bin (GTDB-Tk).
      Notable resource cost: GTDB-Tk's reference data is ~100 GB and its
      `classify_wf` needs substantial memory, so this rule is HPC-only in practice.
- [ ] **Functional annotation** — gene calling and annotation per bin
      (Bakta or Prokka) to give AMR hits genomic context (mobile element
      proximity, plasmid vs. chromosome).
- [ ] **MAG-level AMR** — re-run AMRFinder+/RGI per bin rather than per assembly,
      producing gene × MAG rather than gene × sample calls.

## Phase 3 — analysis-layer extensions

- [ ] **Long-read-native read-to-CARD mapping** — a `minimap2`-based analog of the
      short-read pipeline's `rgi bwt` step, to recover ARGs present in reads but
      lost to assembly (see METHODS.md §6 for why `rgi bwt` itself is not ported).
- [ ] **Compositionally-aware abundance output** — emit CLR-transformed matrices
      alongside the raw count matrices, so downstream comparisons don't treat
      relative abundances as independent.
- [ ] **Hybrid (short + long read) assembly track** — the underlying HCT study has
      paired Illumina data for these samples; a hybrid assembly variant would
      improve per-base accuracy in AMR gene calls.

## Open questions

- **A smoke-test dataset that exercises the AMR stage.** The bundled 10,000-read Zymo D6300 subsample is an older R9.4.1 run (median Q9); under the pipeline's `--nano-hq` setting it assembles only ~0.3 Mb, and no ARGs are called. It demonstrates QC, taxonomy and the zero-ARG code path, but not a positive AMR call. A small public R10.4.1 dataset with a known plasmid-borne ARG would make the walkthrough notebook show the AMR stage end to end.

- **Checkpoint handling for empty assemblies.** `assembled_samples()` filters out
  samples whose assembly produced no contigs above the length threshold. This is
  exercised by the low-biomass failure mode but has not yet been hit on real data;
  it needs a deliberate test with a deliberately empty assembly fixture.
- **Singularity/Apptainer profile.** Per-rule Conda environments are portable but
  slow to build and are resolved against live channels. A container-per-rule
  profile (`--software-deployment-method apptainer`) would be strictly more
  reproducible, and is closer to what a production deployment would use.
- **A committed SLURM profile.** Resource requests currently live inline in the
  rule definitions, tuned against this cluster's node sizes. A
  `profiles/slurm/config.yaml` would separate cluster-specific resource policy
  from the workflow logic, which is the more portable pattern.
- **Bracken's read-length approximation.** The current mitigation is a second,
  assembly-level Kraken2 pass (METHODS.md §4). A long-read-native abundance
  reassignment step would be the real fix, and would need a database built for it.
- **Test coverage beyond the aggregation layer.** `pytest` covers the Python
  merge/summary scripts; the rules themselves are covered only by the smoke-test
  dry-run. Rule-level tests would need small committed fixtures for each stage.