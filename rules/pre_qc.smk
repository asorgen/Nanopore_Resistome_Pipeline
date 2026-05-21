rule nanoplot:
    input:
        fastq=get_fastq,
    output:
        report="results/{sample}/qc/nanoplot/NanoPlot-report.html",
        summary="results/{sample}/qc/nanoplot/NanoStats.txt",
    params:
        outdir="results/{sample}/qc/nanoplot",
    threads: config["nanoplot"]["threads"]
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
