# Outputs gzipped FASTQ rather than the original uncompressed .fastq.
# Downstream rules (assembly, taxonomy) accept gzipped input, and uncompressed
# output was an HPC storage concern in the original bash pipeline.
rule host_removal:
    input:
        trimmed="results/{sample}/trim/{sample}_trimmed.fastq.gz",
        ref=config["host_removal"]["reference"],
    output:
        clean="results/{sample}/host_removal/{sample}_host_removed.fastq.gz",
        flag=touch("results/{sample}/host_removal/.done"),
    threads: config["host_removal"]["threads"]
    resources:
        mem_mb=131072,
        runtime=1440,
    conda:
        "../envs/host_removal.yaml"
    shell:
        """
        minimap2 -ax map-ont -t {threads} {input.ref} {input.trimmed} \
            | samtools view -bS -f 4 - \
            | samtools fastq - \
            | gzip > {output.clean}
        """


rule host_removal_all:
    input:
        expand(
            "results/{sample}/host_removal/{sample}_host_removed.fastq.gz",
            sample=SAMPLES,
        ),
