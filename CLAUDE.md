# Nanopore_Resistome_Pipeline — Claude Code Context

## Snakemake Version and Environment

- **Snakemake version**: 9.22.0 (spec: ≥9.0, <10; pinned in `envs/snakemake.yaml`)
- **Conda environment**: `snakemake` — created 2026-06-05, lives in `$(conda info --base)/envs/snakemake`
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
source "$(conda info --base)/etc/profile.d/conda.sh"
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
bash run_pipeline.sh
```

Run as a plain background process (`nohup ... &`), **not** via `sbatch` — the SLURM executor plugin warns against launching Snakemake from inside a SLURM job. The head process is light enough to run on the login node and survives disconnect via `nohup`; each rule is then submitted as its own separate SLURM job. Logs land in `logs/snakemake.out` / `logs/snakemake.err`. See step 5 and the 2026-06-05 (session 5) entry in the TaskNote for background.

---

## Debugging Failed Jobs

When a job fails, `logs/snakemake.err` names the rule/sample and points to a per-job log at
`.snakemake/slurm_logs/rule_<name>/<sample>/<jobid>.log`. That log has the real shell command,
a process-accounting line (which sub-process actually died vs. which just saw "Broken pipe" as
a downstream symptom), and any SLURM-level message (`oom_kill`, `DUE TO TIME LIMIT`).

**Always follow up with `sacct`** — the log tells you *that* it failed; this tells you *by how much*:

```bash
sacct -j <jobid> --format=JobID,JobName,MaxRSS,Elapsed,State,ExitCode
```

| State / ExitCode | Meaning |
|---|---|
| `OUT_OF_ME+` / `0:125` | OOM-killed — compare `MaxRSS` to `mem_mb` |
| `TIMEOUT` / `CANCELLED ... DUE TO TIME LIMIT` | exceeded `runtime` |
| `COMPLETED` / `0:0` | actually succeeded (Snakemake's own bookkeeping can still flag it as incomplete — see below) |

**Pull the same numbers for every failed job, not just one — the pattern across jobs is the diagnosis:**
- `MaxRSS` scales with input size → genuine sizing problem; raise `mem_mb`/`runtime` and move on.
- `MaxRSS` converges on whatever the *cap* happened to be, regardless of input size, and the
  job dies early relative to its expected total runtime → **not** a sizing problem — something
  is growing unbounded (e.g. a fast producer stage backing up into a slow consumer in a shell
  pipe). Raising `mem_mb` here just buys a later, costlier failure at the new ceiling. Reread
  the `shell:` pipeline, identify which stage is slowest, and check whether a sibling rule with
  a similar pipe *doesn't* fail the same way — that contrast usually pinpoints the bottleneck.
  (Real example: `trim`'s `chopper -t 4 | gzip` backed up in memory because 4-threaded `chopper`
  outpaces single-threaded `gzip`; `host_removal`'s `minimap2 | samtools | gzip` never showed
  this because `minimap2` is the slow stage there. Fix was `gzip` → `pigz -p {threads}`.)

**`IncompleteFilesException` on resubmit**: if a prior run crashed mid-stream, Snakemake may
flag outputs as "incomplete" even though the job actually finished (`sacct` shows `COMPLETED`/`0:0`,
`.done` flag present, output is valid-sized). Don't reach for `--rerun-incomplete` — it wastes
compute re-running multi-hour jobs. Verify via `sacct` + `.done` flags, then clear just those
files with `snakemake --cleanup-metadata <output paths> --configfile config/config.hpc.yaml`.

**Editing a rule's `shell:` after some jobs already completed**: default `--rerun-triggers`
includes `code`, so Snakemake will want to re-run *every* job for that rule — including
already-finished ones — once the shell text changes. Pass
`--rerun-triggers mtime input software-env params` (omitting `code`) to avoid that.

---

## Configuration — Two Files

`config/config.yaml` is the public smoke-test config committed to git. HPC production settings live in `config/config.hpc.yaml` (gitignored — not for public distribution).

| Key | `config.yaml` (smoke/public) | `config.hpc.yaml` (HPC/gitignored) |
|---|---|---|
| `samples` | `config/samples.tsv` | `config/Duke_ONT_Samples.tsv` |
| `host_removal.reference` | `tests/data/refs/smoke_host.fa` | GRCh38.p14.fa (full HPC path — see file) |
| `host_removal.threads` | 4 | 8 |
| `taxonomy.kraken2_db` | `""` (dry-run only — DB too large for CI) | HPC Kraken2 database (full path — see file) |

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
│   └── Duke_ONT_*.tsv      # real HCT sample sheets (gitignored)
├── rules/
│   ├── common.smk          # pandas sample loading; SAMPLES list; get_fastq()
│   ├── pre_qc.smk          # nanoplot + parse_qc (QC sink rule)
│   ├── trim.smk            # chopper quality/length filter
│   ├── host_removal.smk    # minimap2 map-ont → samtools -f 4 → gzip
│   ├── assemble.smk        # metaFlye --meta (checkpoint) + assembled_samples()
│   ├── evaluate.smk        # QUAST + contig-length filter → {sample}_final_assembly.fasta
│   ├── taxonomy.smk        # kraken2 → bracken → krona; merge_kraken_reports
│   ├── amr_nt.smk          # AMRFinder+ (-n) + RGI (-t contig) directly on the assembly
│   └── amr_aa.smk          # Prodigal -p meta → AMRFinder+ (-p) + RGI (-t protein)
├── scripts/
│   ├── parse_qc.py             # parses NanoStats.txt + counts reads in trimmed/clean FASTQs
│   ├── merge_kraken_reports.py # per-sample Bracken .bracken.out -> species x sample TSV
│   ├── assembly_summary.py     # per-sample QUAST report.tsv -> aggregated assembly summary TSV
│   └── merge_amr.py            # per-sample AMRFinder+/RGI outputs -> gene x sample matrix +
│                                # same-locus tool-disagreement report (see file docstring)
├── envs/                   # per-rule conda env specs
│   ├── snakemake.yaml      # Snakemake >=9, <10 — the head environment
│   ├── qc.yaml             # NanoPlot, python
│   ├── trim.yaml           # chopper
│   ├── host_removal.yaml   # minimap2, samtools
│   ├── assembly.yaml       # flye, quast, bbmap (reformat.sh), pandas
│   ├── taxonomy.yaml       # kraken2, bracken, krona, krakentools, pandas
│   └── amr.yaml             # ncbi-amrfinderplus, rgi, prodigal, pandas, numpy
└── tests/
    ├── data/               # smoke-test data (synthetic reads + synthetic host ref)
    │   └── fixtures/       # tiny per-sample tool-output fixtures for merge_*.py tests
    ├── test_merge_kraken.py
    ├── test_assembly_summary.py
    └── test_merge_amr.py
```

---

## Key Design Choices

- **No Porechop**: most Duke samples were basecalled with Dorado, which strips adapters — measured residual adapter is ~0.001% of reads on Dorado samples. It is **not** true for the two Guppy-basecalled samples (D00001PRE 0.185%, D00002D10 0.030%), but adding Porechop-ABI was tested on D00001PRE (the heaviest-adapter sample) and came out neutral-to-slightly-negative, so chopper still handles quality + length filtering only.
- **`--nano-hq` not `--nano-raw`, applied uniformly**: note the cohort is **not** Q20+ — measured median read quality is Q9.5–Q18.6 and no sample reaches Q20, so this is not justified by read accuracy. It is chosen because (a) a uniform mode avoids a per-sample parameter correlated with timepoint (median Q vs timepoint rho=0.763, p=0.0015; low-quality samples are disproportionately pre-transplant/early, so a quality-keyed rule would manufacture a spurious time trend in ARG yield), (b) it is the only mode that assembles D00001D28, which OOM-killed at 700 GB after 5d06h under `--nano-raw`, and (c) the measured cost is small: at the quality boundary (D00001D1, Q13.6, Dorado) `--nano-raw` gained 2.2% bases while losing 12.1% of N50. The two Guppy/R9.4.1 samples are under-assembled by roughly 10% — a stated limitation, handled in analysis.
- **`--min-overlap` is not set**: Flye auto-selects it per sample from the read-length distribution. A previously hardcoded 2000 was wrong in both directions (Flye picks 1000 at reads N50 5,160 and 3000 at reads N50 7,014).
- **Cohort heterogeneity**: samples span two platforms (MinION R9.4.1 ×2, PromethION R10.4.1 ×12), Guppy and Dorado, `fast`/`hac`/`sup` models, and 4 kHz/5 kHz sampling. Per-sample provenance is in `HCT_Gut_Resistome_Data/data_dictionaries/ont_sequencing_enriched.txt`. This heterogeneity correlates with timepoint and is a study-level confound that no assembly setting fixes.
- **Output format**: host_removal writes gzipped FASTQ (`.fastq.gz`) to save storage.
- **rule all targets**: `host_removal_all` + `parse_qc_all` — the pipeline completes when all samples have clean reads and a per-sample QC summary TSV.
- **SLURM resources**: integer minutes for `runtime` (executor plugin format), MB for `mem_mb`.
- **Conda frontend**: always pass `--conda-frontend conda` (not mamba) to avoid solver conflicts on the HPC.

---

## GRCh38 Reference Location (HPC)

```
<project_dir>/HCT_Gut_Resistome_Sequence_Processing/databases/GRCh38/GRCh38.p14.fa   (full path in config/config.hpc.yaml, gitignored)
```

---

## HCT Study Context

This pipeline processes ONT long-read FASTQ files for the HCT Gut Resistome Study (Duke cohort, 14 samples). It is a Snakemake refactor of the bash pipeline at `HCT_Gut_Resistome_Sequence_Processing/`, now covering pre-QC through assembly, taxonomy, and AMR annotation (nucleotide- and protein-level).
