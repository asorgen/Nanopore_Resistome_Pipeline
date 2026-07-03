rule nanoplot:
    input:
        # get_fastq defined in common.smk
        fastq=get_fastq,
    output:
        report="results/{sample}/qc/nanoplot/NanoPlot-report.html",
        summary="results/{sample}/qc/nanoplot/NanoStats.txt",
        flag=touch("results/{sample}/qc/nanoplot/.done"),
    params:
        outdir="results/{sample}/qc/nanoplot",
    threads: config["nanoplot"]["threads"]
    resources:
        mem_mb=16000,
        runtime=8 * 60,
    conda:
        "../envs/qc.yaml"
    shell:
        "NanoPlot --fastq {input.fastq} --outdir {params.outdir} --threads {threads}"


rule nanoplot_all:
    input:
        expand(
            "results/{sample}/qc/nanoplot/NanoPlot-report.html",
            sample=SAMPLES,
        ),


rule parse_qc:
    input:
        nanostats="results/{sample}/qc/nanoplot/NanoStats.txt",
        trimmed="results/{sample}/trim/{sample}_trimmed.fastq.gz",
        clean="results/{sample}/host_removal/{sample}_host_removed.fastq.gz",
    output:
        summary="results/{sample}/qc/qc_summary.tsv",
        flag=touch("results/{sample}/qc/.done"),
    resources:
        # Falls back to --default-resources (mem_mb=4000 runtime=30) without this block.
        # parse_qc.py line-counts both trimmed and host-removed gzipped FASTQs (up to ~117 GB
        # compressed each) via Python's gzip module — observed TIMEOUT at 30 min on the largest
        # samples (D00001D54, D00002D15, D00002D29), with MaxRSS approaching the 4 GB default cap.
        mem_mb=16000,
        runtime=360,
    conda:
        "../envs/qc.yaml"
    shell:
        """
        python scripts/parse_qc.py \
            --nanostats {input.nanostats} \
            --trimmed {input.trimmed} \
            --clean {input.clean} \
            --sample-id {wildcards.sample} \
            --output {output.summary}
        """


rule parse_qc_all:
    input:
        expand("results/{sample}/qc/qc_summary.tsv", sample=SAMPLES),
