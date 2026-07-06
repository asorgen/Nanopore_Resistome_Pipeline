Nanopore Resistome Pipeline
============================

Snakemake workflow for Oxford Nanopore long-read metagenomic analysis of the
HCT gut resistome study: read QC, host removal, taxonomic classification,
*de novo* assembly, and nucleotide-/protein-level AMR gene detection
(AMRFinder+, RGI).

This report bundles the per-sample QC summary, the top-species taxonomy
figure, and the AMR gene heatmap produced by the aggregation stage
(``scripts/summarize.py``). See ``METHODS.md`` for tool-choice rationale.