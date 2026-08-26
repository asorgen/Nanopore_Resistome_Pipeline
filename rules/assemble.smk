from pathlib import Path


# metaFlye can legitimately fail or emit no contigs on very low-biomass
# post-host-removal samples (a real, recurring failure mode in the HCT bash
# pipeline). `|| true` lets this rule finish instead of crashing the whole
# Snakemake run; the checkpoint below is what lets downstream rules detect a
# missing assembly.fasta and skip the sample gracefully instead of failing on
# a file-not-found.
checkpoint assemble:
    input:
        clean="results/{sample}/host_removal/{sample}_host_removed.fastq.gz",
    output:
        outdir=directory("results/{sample}/assembly"),
    params:
        min_overlap=config["assembly"]["min_overlap"],
        extra=config["assembly"]["extra"],
        target_bases=config["assembly"].get("target_bases", ""),
    threads: config["assembly"]["threads"]
    resources:
        # 128GB (131072) OOM-killed 8/14 real samples; raised to 256GB (262144),
        # which fixed the smallest of those (73GB compressed input, D00001D54)
        # but 256GB *also* OOM-killed the remaining 7 (125-159GB compressed) --
        # MaxRSS converged at exactly the new cap again, still a clean size
        # correlation, not unbounded growth. Rough linear extrapolation from the
        # 73GB-succeeds-at-256GB / 125-159GB-fails-at-256GB boundary puts the
        # largest samples' real need around 450-600GB; raised to 600GB. Orion
        # str-c5x/c6x nodes have 1.5TB RAM, so this comfortably fits a single
        # node (confirmed via `sinfo -N` before raising).
        #
        # 600GB/48h round: 2 of 9 in-flight jobs completed (D00001D54 in 36.6h
        # at 92.7% of 256GB; D00002D29 in 41.5h at 69.9% of 600GB) -- runtime is
        # the binding constraint for large metaFlye --meta assemblies, not just
        # memory, and doesn't track cleanly with input size (a 97GB sample
        # timed out while a 125GB sample finished). 7 samples hit the 48h
        # (runtime=2880) cap; 2 of those were also close to their mem cap
        # (94.5%/95.6% of 600GB) so raised mem_mb too, not just runtime.
        #
        # 700GB/96h round: 13/14 samples completed cleanly, several larger than
        # D00001D28 (e.g. D00002D22, 148GB compressed vs D00001D28's 145GB,
        # finished in 80.8h) -- confirming again that runtime tracks per-sample
        # assembly complexity, not input size. D00001D28 alone timed out a
        # *second* time at 96h with MaxRSS a stable 576GB (82.3% of the 700GB
        # cap, same as its earlier check) -- a genuine complexity outlier, not
        # a sizing problem on either axis. Raised runtime only (memory has
        # comfortable headroom) to 144h for this last remaining sample.
        # D00001D28: 5 timeouts across 48h/96h/144h/144h/200h caps. The
        # 100Gb filtlong runs (max 800GB/200h) failed because str-bm1 (1.5TB
        # node) caused Flye to grind -- memory-constrained even though no OOM.
        # Previously assembled successfully in the bash pipeline at 32 threads,
        # 3,900 GB, 120h with full reads on a 4TB node (str-abm1/bm5/bm6).
        # Matching those settings here: no filtlong, 32 threads via
        # config.hpc.yaml, 3,900 GB, 144h (120h + buffer).
        # D00001D28: all prior runs used --nano-raw but should use --nano-hq —
        # Duke samples were basecalled with Dorado (Q20+), and --nano-hq uses
        # stricter overlap detection that keeps the graph tractable for
        # high-coverage samples (D00001D28 overlap coverage: 29363x). Bash
        # pipeline used --nano-hq at 500GB/32t/120h and succeeded. Matched here.
        mem_mb=512000,
        runtime=8640,
    conda:
        "../envs/assembly.yaml"
    shell:
        # --nano-hq, applied uniformly to every sample. The cohort's measured median
        # read quality is Q9.5-18.6 -- no sample is Q20+, so the mode is NOT justified
        # by read accuracy alone. It is chosen because (a) a uniform mode avoids a
        # per-sample parameter that would correlate with timepoint (median read quality
        # vs timepoint: rho=0.763, p=0.0015 -- low-quality samples are disproportionately
        # pre-transplant/early, so a quality-keyed rule would manufacture a spurious time
        # trend in ARG yield), (b) it is the only mode that assembles D00001D28, which
        # OOM-killed at 700GB after 5d06h under --nano-raw, and (c) the cost is small on
        # this data: at the quality boundary (D00001D1, Q13.6, Dorado) --nano-raw gained
        # only 2.2% bases while losing 12.1% of N50. The two Guppy/R9.4.1 samples
        # (D00001PRE, D00002D10) are genuinely under-assembled by ~10% -- recorded as a
        # limitation, handled in analysis rather than by a per-sample mode.
        #
        # min_overlap is left EMPTY by default so Flye auto-selects per sample from the
        # read-length distribution. The previous hardcoded 2000 was wrong in both
        # directions: Flye picks 1000 for D00001D21 (reads N50 5,160) and 3000 for
        # D00002D29 (reads N50 7,014), where 2000 cost 23% more contigs and 10.7% of N50.
        # Set assembly.min_overlap to a number only to deliberately override that.
        #
        # --meta enables metaFlye's uneven-coverage metagenome mode.
        #
        # If target_bases is set, filtlong pre-downsamples before assembly.
        # metaFlye's --asm-coverage is incompatible with --meta (Flye 2.9.6),
        # so external downsampling is the only option. Temp file is removed
        # after assembly.
        """
        _ov=""
        if [ -n "{params.min_overlap}" ]; then _ov="--min-overlap {params.min_overlap}"; fi

        if [ -n "{params.target_bases}" ]; then
            _tmpfq="{output.outdir}_downsampled.fastq"
            filtlong --target_bases {params.target_bases} {input.clean} > "$_tmpfq"
            flye --nano-hq "$_tmpfq" --out-dir {output.outdir} --meta \
                $_ov -t {threads} {params.extra} || true
            rm -f "$_tmpfq"
        else
            flye --nano-hq {input.clean} --out-dir {output.outdir} --meta \
                $_ov -t {threads} {params.extra} || true
        fi
        """


def assembly_fasta(wildcards):
    """Resolve assembly.fasta from the `assemble` checkpoint for one sample.

    Going through checkpoints.assemble.get() (rather than a plain f-string path)
    is what makes this a real checkpoint dependency: Snakemake waits for assemble
    to finish for this sample, then re-evaluates the DAG before deciding whether
    downstream rules run at all.
    """
    outdir = checkpoints.assemble.get(sample=wildcards.sample).output.outdir
    return f"{outdir}/assembly.fasta"


def assembled_samples():
    """Samples where metaFlye produced a non-empty assembly.fasta.

    Excluding failed/empty assemblies here is what lets assemble_all,
    evaluate_all, and kraken2_assembly_all skip those samples gracefully
    instead of every downstream rule crashing on a missing file.
    """
    keep = []
    for sample in SAMPLES:
        outdir = checkpoints.assemble.get(sample=sample).output.outdir
        fasta = Path(outdir) / "assembly.fasta"
        if fasta.exists() and fasta.stat().st_size > 0:
            keep.append(sample)
    return keep


# Targets the checkpoint's own directory output (always created, even on a
# failed/empty assembly) over the static SAMPLES list -- NOT assembled_samples().
# assembled_samples() requires every checkpoint to have already run before it can
# return anything, so routing this rule through it serializes all 14 metaFlye
# jobs (Snakemake can only discover one missing checkpoint at a time inside that
# loop). Targeting the directory directly lets Snakemake schedule all 14
# checkpoint jobs in parallel; assembled_samples() is still used downstream
# (evaluate_all, assembly_summary, cleanup_assembly_all) where filtering out
# failed assemblies is actually required.
rule assemble_all:
    input:
        expand("results/{sample}/assembly", sample=SAMPLES),
