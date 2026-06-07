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
        runtime=12 * 60,
    conda:
        "../envs/trim.yaml"
    shell:
        # gzip is single-threaded and can't keep up with chopper's filtered-read output rate;
        # the resulting backlog accumulates in memory and grows unbounded (observed climbing
        # linearly past 64 GB before being OOM-killed). pigz -p matches chopper's thread count
        # so compression keeps pace and the backlog stays bounded.
        "gunzip -c {input.fastq} | chopper -q {params.min_quality} -l {params.min_length} -t {threads} | pigz -p {threads} > {output.trimmed}"


rule trim_all:
    input:
        expand("results/{sample}/trim/{sample}_trimmed.fastq.gz", sample=SAMPLES),
