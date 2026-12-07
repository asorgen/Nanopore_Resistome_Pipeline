# Methods & Design Choices

This document explains *why* each tool/parameter was chosen, with particular
attention to where this pipeline diverges from a typical short-read
resistome workflow. Operational/debugging notes (SLURM resource tuning,
troubleshooting a failed job) live in [CLAUDE.md](CLAUDE.md) instead — this
file is about scientific and methodological rationale, not HPC mechanics.

## 0. Why a Snakemake refactor

The original pipeline was a set of SLURM batch scripts chained by hand:
each stage was submitted once the previous one was seen to have finished,
with sample lists maintained as text files and re-runs handled by editing
those lists. That works, and it produced the study's results — but it puts
three things on the operator that a workflow manager should own.

**Dependency resolution.** With batch scripts, "what still needs to run" is
a question the operator answers by looking at the filesystem. Snakemake
derives it from the rule graph, so a partially-failed run is resumed by
re-issuing the same command rather than by reconstructing which samples got
how far. This matters at this pipeline's failure rate: metaFlye on real ONT
metagenomes routinely fails a subset of samples on resources, and the
correct next action is "re-run exactly the failed samples, touch nothing
else."

**Per-rule software environments.** The bash pipeline ran against
whatever was loaded in the shell (`module load`, a shared conda env), which
makes the software environment an implicit, unversioned input. Snakemake's
`conda:` directive pins an environment per rule, so tools with conflicting
dependencies coexist and the environment is declared in the repo rather
than in the operator's shell history. This project has a concrete example
of the failure mode that prevents: a stale protein reference in a shared
`rgi` environment silently produced 0-ARG reports (see §6).

**Provenance.** Snakemake records the code, parameters, and inputs behind
each output, and `--report` bundles the run into a self-contained HTML
artifact. With batch scripts, the parameters used for a given result live
in whichever version of the script was on disk that day.

The trade is real and worth stating: the DAG is harder to reason about than
a linear script, checkpoint semantics (used here for assembly, whose output
sample set isn't known ahead of time) are genuinely subtle, and a
misconfigured aggregator rule can silently serialize work that should run
in parallel. Those costs are paid once at authoring time; the batch-script
costs above are paid on every run.

## 1. Read QC — NanoPlot

NanoPlot (rather than FastQC) is used because it's built for long-read
platforms: its default plots (read length vs. quality, cumulative yield)
are the ones that matter for ONT data, where read length varies by orders
of magnitude within a single run in a way short-read QC tools don't expect.

## 2. Trimming — chopper, no Porechop

Duke samples were basecalled with Dorado (≥0.4.1), which strips adapters
during basecalling — this makes a dedicated adapter-trimming step
(Porechop/Porechop-ABI) redundant. `chopper` handles quality and length
filtering only. If a future dataset comes from an older basecaller or
third-party base-calling that doesn't strip adapters, a Porechop-ABI step
should be added before `chopper`.

**Known limitation — chopper forced to single-threaded (`-t 1`) on real
data.** `chopper`'s multi-threaded mode routes filtered records through an
*unbounded* channel to a single sequential writer thread
([source](https://github.com/wdecoster/chopper/blob/master/src/main.rs)).
When the writer can't keep pace with N−1 parallel filter threads, records
queue up in memory with no backpressure, growing for the life of the run
regardless of input size or downstream tooling. This was diagnosed on real
HCT samples (OOM at 16 GB, then 64 GB, then 80 GB — always still climbing,
unaffected by streaming the input or swapping `gzip` for `pigz`, which
confirmed the bottleneck was internal to `chopper`, not I/O). `-t 1` takes
chopper's fully sequential read→filter→write path instead, which has no
channel and therefore bounded memory. `config.hpc.yaml` forces
`trim.threads: 1` for exactly this reason.

## 3. Host Removal — minimap2 + samtools

`minimap2 -ax map-ont` (rather than a short-read aligner like BWA or
Bowtie2) is required for ONT reads: it's a long-read-aware, error-tolerant
aligner tuned for ONT's read length and error profile, where short-read
aligners' seed-and-extend assumptions don't hold. Unmapped reads
(`samtools view -f 4`) are kept as the host-depleted output; output is
gzipped FASTQ rather than uncompressed, matching the original bash
pipeline's storage-conscious convention (downstream assembly/taxonomy
rules all accept gzipped input directly).

## 4. Taxonomic Classification — Kraken2 + Bracken + Krona

Kraken2 classification works the same way regardless of read length (it's
k-mer-based, not alignment-based), so no long-read-specific substitution
is needed there.

**Known limitation — Bracken's `read_length` parameter is a short-read
concept applied to long reads.** Bracken re-estimates abundance using a
Kraken2 database's precomputed k-mer distribution at a *fixed* read length
— a parameter that assumes short, uniform-length reads. HCT ONT reads are
long and variable (median ~3–4 kb post-trim), which doesn't fit this
model. `bracken_read_length: 150` is used because it's the longest k-mer
distribution available in the HPC Kraken2 database, not because it's a correct
match for the input. This is a known approximation, not a bug — a
long-read-native reassignment tool (unavailable in this database) would be
the more correct fix. To reduce reliance on this approximation, a second,
assembly-level Kraken2 pass (`kraken2_assembly`, `rules/taxonomy.smk`)
classifies the final filtered contigs directly, sidestepping Bracken's
read-length assumption entirely for that portion of the analysis.

## 5. Assembly — metaFlye + QUAST

`flye --meta` is metaFlye's uneven-coverage metagenome mode, appropriate
for a community sample rather than a single genome. `--nano-raw` (not
`--nano-hq`) is used because the input is Dorado-basecalled raw ONT reads
post-host-removal — not the higher-accuracy Q20 output `--nano-hq`
expects. `--genome-size` is intentionally left unset: `--meta` mode
estimates per-component coverage on its own and doesn't need a target
genome size (unlike single-genome Flye assembly).

`min_overlap` (metaFlye's minimum read overlap for unitig construction) is
a sensitivity/specificity trade-off: raising it discards short, noisy
overlaps at the cost of losing some real short overlaps — relevant on ONT
data's higher per-base error rate compared to short reads.

QUAST evaluates the raw metaFlye assembly; a post-QUAST length filter
(`min_contig_length: 1500`, via BBMap's `reformat.sh`) then produces the
canonical `{sample}_final_assembly.fasta` all downstream rules (taxonomy,
AMR) consume. This mirrors the short-read pipeline's contig filter —
contigs below this length are mostly partial genes and add noise to
downstream gene-level calls rather than signal.

metaFlye's memory and runtime requirements on large real ONT metagenome
samples (100+ GB compressed input) are substantial and were tuned
iteratively against real job failures; see the `assemble` rule's inline
comments in `rules/assemble.smk` for the full resource-tuning history —
that's operational detail, not a methods choice.

## 6. AMR Detection — AMRFinder+ + RGI, nucleotide- and protein-level

This is the pipeline's most differentiated stage relative to a basic
resistome workflow: it runs **two independent AMR callers** at **two
independent input representations** of the same assembly, then
reconciles all four result sets.

### Why AMRFinder+ *and* RGI, not just one

AMRFinder+ (NCBI) and RGI/CARD use different reference databases and
calling strategies. AMRFinder+ has broad coverage of the curated NCBI
reference gene set with relatively strict thresholds; RGI/CARD is the
community standard for resistance-mechanism classification and includes
more allele-level variants. Running both and comparing gives higher
sensitivity (a gene one tool's search parameters miss can still turn up in
the other) and a form of cross-validation. Disagreements between the two
tools are surfaced, not silently resolved — see `scripts/merge_amr.py`
below.

### Why nucleotide-level *and* protein-level, not just one

`rules/amr_nt.smk` runs AMRFinder+ (`-n`) and RGI (`-t contig`) directly
against the nucleotide assembly. `rules/amr_aa.smk` runs Prodigal ORF
prediction first, then AMRFinder+ (`-p`) and RGI (`-t protein`) against
the predicted proteins. These are genuinely different search strategies
(translated nucleotide search vs. search against externally-called ORFs)
that can disagree on ORF boundaries and catch different partial/fragmented
genes — running both is again a sensitivity trade, not redundant work.

**Prodigal `-p meta`** (metagenome mode) is used because it doesn't
require training data and handles fragmented, multi-organism assemblies
better than Prodigal's default single-genome mode — the standard choice
for metagenomic ORF prediction.

### RGI BWT skipped for the long-read variant

The short-read version of this pipeline also runs RGI BWT
(`rgi bwt --aligner bwa`), which maps reads directly against the CARD
reference using a short-read aligner (BWA or Bowtie2). This step is
**not** ported to the long-read pipeline: BWA/Bowtie2 are short-read
aligners and produce poor results on raw ONT reads (median ~3–4 kb, high
per-base error rate) — the seed-and-extend assumptions those aligners make
don't hold at ONT's error profile. The assembly-based approaches
(`rgi main` against metaFlye contigs, in both `amr_nt` and `amr_aa`) are
the methodologically appropriate strategy for long reads instead. A future
option would be direct long-read-to-CARD mapping via `minimap2`, but
that's out of scope for the current pipeline (see `ROADMAP.md` for planned
Phase 2 work).

### RGI database loading — why `--local`, not a plain `rgi load`

`rgi load --card_json card.json` only refreshes CARD's annotation JSON; it
does **not** rebuild the BLAST/DIAMOND protein reference that `rgi main`
actually aligns against. If that reference is stale relative to the loaded
`card.json` — observed in practice in this project's shared `rgi` conda
environment, where the packaged protein reference predated the CARD
version being loaded — every BLAST/DIAMOND hit resolves to a model ID
absent from the loaded JSON and is **silently dropped**, producing a
report of 0 ARGs with no error or warning. Both `rgi_nt` and `rgi_aa`
instead run:

```bash
rgi load --card_json card.json --card_annotation card_database_v4.0.1.fasta --local
rgi main -i <input> -t <contig|protein> -o <prefix> --local --clean
```

`--local` builds a self-contained `localDB/` from the matching annotation
FASTA in the current working directory, which fixes the stale-reference
problem. It has a second consequence worth noting: because `localDB/` is
written to the *current working directory*, each rule first `cd`s into a
per-sample output directory before running `rgi load`/`rgi main` — without
that, parallel per-sample SLURM jobs (this pipeline routinely runs 14 at
once) would all write to the same shared-cwd `localDB/` and clobber each
other.

### Reconciling AMRFinder+ and RGI — `scripts/merge_amr.py`

AMRFinder+ and RGI use incompatible gene-naming and drug-class
vocabularies (e.g. `blaCTX-M-15` vs. `CTX-M-15`; `GLYCOPEPTIDE` vs.
`glycopeptide antibiotic`), so matching calls between the two tools by
gene-name string would either miss real matches or require inventing
gene-family normalization rules. `merge_amr.py` instead matches same-sample
calls by **genomic locus**, then separately flags cases where the two
tools' gene name and/or (normalization-tolerant) drug class disagree at
that locus — a disagreement is a feature to review, not an error.

Locus matching is reliable in the protein-level (`amr_aa`) track because
both AMRFinder+ and RGI consume the *same* Prodigal-numbered `.faa` file
and therefore share a common ORF-id space. It is **not** reliable in the
nucleotide-level (`amr_nt`) track: AMRFinder+'s `-n` mode assigns its own
internal blastx-derived protein ids, while RGI's `-t contig` mode
independently runs its own Prodigal call on the raw contig — the two
tools' ORF numbering doesn't correspond to the same locus space in that
track. This was confirmed by inspecting a real `amrfinder -n` run's output
header. Consequently, the nucleotide-level disagreement report
(`results/amr/nt_disagreements.tsv`) will typically be sparse — this is an
expected, documented limitation of comparing two independently-called ORF
sets without genomic-coordinate overlap matching (out of scope here), not
a bug. The gene × sample abundance matrix itself is unaffected and remains
valid for both tracks.

## 7. Compositional considerations for taxonomic comparisons

The pipeline's aggregation layer (`scripts/merge_kraken_reports.py`,
`scripts/merge_amr.py`) emits taxon × sample and gene × sample matrices of
counts and relative abundances. These are **compositional** data: sequencing
returns a fixed-size sample of a community, so what is measured is each
taxon's share of a total, not its absolute abundance. A real increase in one
organism necessarily lowers every other organism's proportion, whether or not
those organisms changed at all.

The practical consequences for anyone using these matrices:

- **Correlations between taxa are not interpretable at face value.** Because
  the proportions sum to one, taxa are negatively correlated by construction.
  Co-occurrence or co-exclusion inferred directly from these columns is
  partly an artifact of the constraint, not biology.
- **Between-sample comparison needs a ratio-based transform**, not raw
  proportions — CLR (centered log-ratio) or ALR against a chosen reference is
  the standard choice, with a zero-replacement strategy chosen deliberately
  since metagenomic matrices are sparse.
- **Long-read data has an additional wrinkle**: Kraken2 classifies reads, and
  ONT reads vary in length by orders of magnitude, so a read-count-derived
  proportion weights a 40 kb read the same as a 1 kb one. Base-weighted
  abundance is the more defensible quantity for long reads.

This pipeline deliberately stops at the count/proportion matrices and does
**not** apply a transform: the appropriate choice depends on the downstream
question (differential abundance, ordination, correlation network), and
baking one in would hide it from the analyst. A CLR-transformed output
alongside the raw matrices is on the roadmap (`ROADMAP.md`, Phase 3).

## 8. What changes at production scale

This repository is configured to run end-to-end on a laptop against the
committed smoke-test dataset. Everything below is what a production
deployment adds — stated explicitly, because the gap between "runs on the
demo data" and "runs on a cohort" is where most workflow repos are silent.

- **A committed SLURM profile.** Resource requests (`mem_mb`, `runtime`) are
  currently inline in the rule definitions, tuned against this cluster's node
  sizes. Production practice is a `profiles/slurm/config.yaml` holding
  partition, account, and per-rule resource policy, so cluster-specific
  configuration is separable from workflow logic. The real tuning history for
  `assemble` — which needed a 4 TB node to complete the hardest sample — is a
  good illustration of why that policy is cluster-specific and does not belong
  hardcoded in the rule.
- **Containers instead of Conda.** Per-rule Conda environments are portable
  but are resolved against live channels, so a rebuild months later can
  produce different versions. `envs/*.lock.yaml` mitigates this;
  `--software-deployment-method apptainer` with per-rule containers removes
  it, and is the standard for regulated or long-lived deployments.
- **Reference databases become the deployment problem.** The Kraken2 database,
  GRCh38, and CARD are all external, versioned artifacts far too large to
  commit. At scale these need a documented provenance and version per run —
  which database build produced which result — since a Kraken2 DB built to a
  given RefSeq snapshot silently determines which taxa are detectable at all.
  This is not hypothetical for the parent study: several species were absent
  from the available database build and therefore invisible to classification.
- **Bin-level resolution (GTDB-Tk) is HPC-only.** The Phase 2 binning track in
  `ROADMAP.md` requires ~100 GB of reference data and high-memory nodes. That
  is a deliberate scope boundary for this repository, not an oversight.
- **Scale-out beyond one cluster.** Snakemake's storage plugins allow inputs
  and outputs to live in object storage rather than a shared filesystem, which
  is what a cloud or multi-site deployment would require. Nothing in the rule
  definitions assumes a POSIX path beyond the `results/` prefix, so this is a
  configuration change rather than a rewrite.

## What this pipeline does NOT do

Stated plainly, so the scope is unambiguous:

- **No assembly polishing.** No Racon/Medaka polishing pass after metaFlye.
  ONT assemblies retain residual per-base error, which matters most for
  variant-level and allele-level AMR claims — treat gene *presence* calls as
  the supported output, not SNP-level resistance-allele assignment.
- **No MAG-level resolution.** AMR calls are per assembly, not per recovered
  genome, so a gene cannot currently be attributed to a specific organism
  (Phase 2, `ROADMAP.md`).
- **No RGI BWT for long reads** (§6) — assembly-based calling instead, which
  means ARGs present in reads but lost to assembly are not recovered.
- **No batch-effect modeling or normalization.** Run-to-run and sequencing-batch
  effects are not modeled; the pipeline emits matrices, and correcting them is
  the analyst's decision (§7).
- **No short-read or hybrid track.** Long-read only, despite the parent study
  having paired Illumina data for the same samples.
- **No statistical analysis.** No differential abundance testing, ordination,
  or hypothesis testing — this is a processing pipeline that ends at tidy
  matrices and descriptive figures.

## Known limitations (summary)

- **Trimming**: `chopper` forced to `-t 1` on real HPC runs due to an
  internal unbounded-memory bug in its multi-threaded path.
- **Taxonomy**: Bracken's `read_length` parameter is a short-read concept;
  applying it to long ONT reads is a documented approximation, mitigated
  by an assembly-level Kraken2 pass.
- **AMR — RGI BWT**: not run for long reads (short-read-native aligners
  don't suit ONT's error profile); assembly-based `rgi main` is used
  instead.
- **AMR — nucleotide-track disagreement detection**: `merge_amr.py`'s
  same-locus disagreement report is expected to be sparse for the
  `amr_nt` track specifically, since AMRFinder+ and RGI call ORFs
  independently there (unlike `amr_aa`, where both consume the same
  Prodigal-numbered proteins).
