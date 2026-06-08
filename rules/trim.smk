# Newer basecallers (Guppy >=6, Dorado) strip adapters at basecalling, making Porechop
# redundant. chopper handles quality + length filtering only. If raw FASTQ still carries
# adapters (older data / third-party basecalling), add a Porechop-ABI step before chopper.
rule trim:
    input:
        fastq=get_fastq,
    output:
        trimmed="results/{sample}/trim/{sample}_trimmed.fastq.gz",
        flag=touch("results/{sample}/trim/.done"),
    params:
        min_quality=config["trim"]["min_quality"],
        min_length=config["trim"]["min_length"],
    threads: config["trim"]["threads"]
    resources:
        mem_mb=80000,
        runtime=24 * 60,
    conda:
        "../envs/trim.yaml"
    shell:
        # chopper's multi-threaded mode (-t > 1) routes filtered records through an
        # *unbounded* crossbeam channel to a single sequential writer thread (confirmed in
        # its source: github.com/wdecoster/chopper/blob/master/src/main.rs). When the writer
        # can't keep up with N-1 parallel filter threads, records queue up in memory with no
        # backpressure — growing linearly for the life of the run regardless of input method
        # or downstream tooling (observed OOM at 16 GB, 64 GB, then 80 GB in succession,
        # always still climbing — neither the gunzip-streaming fix nor a gzip->pigz swap
        # changed this, because the bottleneck is internal to chopper, upstream of its stdout).
        # With -t 1, chopper takes a fully sequential read->filter->write path with no channel
        # at all — genuinely bounded memory. config.hpc.yaml forces trim.threads=1 for exactly
        # this reason; pigz is kept here mainly so {threads}=1 degrades gracefully to ~gzip.
        "gunzip -c {input.fastq} | chopper -q {params.min_quality} -l {params.min_length} -t {threads} | pigz -p {threads} > {output.trimmed}"


rule trim_all:
    input:
        expand("results/{sample}/trim/{sample}_trimmed.fastq.gz", sample=SAMPLES),
