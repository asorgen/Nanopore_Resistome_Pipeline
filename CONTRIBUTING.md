# Contributing

## Workflow

1. Fork the repository and create a branch off `master`
   (`git checkout -b add-binning-rule`).
2. Make your change, with a dry-run and `pytest` passing locally (below).
3. Open a pull request describing what changed and, for any new tool, why that
   tool over the alternatives — tool-choice rationale belongs in
   [METHODS.md](METHODS.md), not just the PR description.

## Setup

```bash
conda env create -f envs/snakemake.yaml
conda activate snakemake
```

Per-rule tool environments are built automatically by Snakemake on first run
(`--use-conda`); you do not install them yourself.

## Adding a new rule

Rules live in `rules/*.smk`, one module per pipeline stage. To add a stage:

1. **Environment** — add `envs/<stage>.yaml` listing the tools with a *minimum
   version* for every dependency (`flye>=2.9`, not `flye`). Do not hand-write a
   lock file; see "Environment lock files" below.
2. **Rule module** — add `rules/<stage>.smk`. Follow the conventions already in
   the repo:
   - outputs under `results/{sample}/<stage>/`
   - `conda: "../envs/<stage>.yaml"` on every rule that shells out to a tool
   - `threads:` and tunable parameters read from `config`, not hardcoded
   - `resources: mem_mb=..., runtime=...` (MB and *integer minutes* — the SLURM
     executor's format), with a comment saying whether the numbers are tuned
     against real runs or are placeholders
   - a `<stage>_all` aggregator rule collecting the per-sample outputs
   - if the stage runs only on samples with a non-empty assembly, gate it on
     `assembled_samples()` (see `rules/amr_nt.smk` for the pattern)
3. **Include it** — add `include: "rules/<stage>.smk"` to the `Snakefile`.
4. **Wire it into `rule all`** — add `rules.<stage>_all.input`.
5. **Config** — add any new keys to `config/config.yaml` with smoke-test-safe
   values. Real/HPC values go in `config/config.hpc.yaml`, which is gitignored;
   note that nested dicts are replaced wholesale on merge, not deep-merged, so an
   override block must list every key in that block.

## Adding to the Python layer

Aggregation and plotting code lives in `scripts/`. Each script should be
runnable standalone via `argparse` (the rules invoke them as CLIs), and every
new script needs a matching `tests/test_<name>.py` with fixtures under
`tests/data/fixtures/`. Keep fixtures tiny and committed — they are what makes
the test suite runnable without real sequencing data.

## Running tests

```bash
pytest -v                                          # Python aggregation layer
snakemake --use-conda --conda-frontend conda -n    # DAG builds and resolves
snakemake --use-conda --conda-frontend conda --cores 4   # full smoke-test run
```

All three should pass before opening a PR. The smoke-test run uses
`config/config.yaml`, which points at the committed 10,000-read mock-community
dataset and a synthetic host reference — no real data or HPC access required.

Linting is configured in `pyproject.toml` (ruff, line length 100):

```bash
ruff check scripts tests
```

## Environment lock files

`envs/*.yaml` declares minimum versions (portable — what you install from);
`envs/*.lock.yaml` records the exact resolved versions from a real run (the
reproducibility receipt). Both are committed. Regenerate a lock file only from
an environment that has actually produced results:

```bash
conda env export --no-builds -p .snakemake/conda/<hash> > envs/<stage>.lock.yaml
```

then replace the exported `name:`/`prefix:` lines (which contain absolute local
paths) with `name: <stage>-lock`, and trim the `channels:` list to the channels
the packages actually came from — `conda env export` also emits whatever is in
your local `.condarc`, which is not part of the environment definition.

Note that editing an `envs/*.yaml` changes its Snakemake hash, so the
environment is rebuilt on the next run. This does not re-trigger completed jobs
under the repo's default `--rerun-triggers` (see `run_pipeline.sh`).