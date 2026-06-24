from pathlib import Path


rule evaluate:
    input:
        assembly=assembly_fasta,
    output:
        report="results/{sample}/evaluate/report.tsv",
        flag=touch("results/{sample}/evaluate/.quast.done"),
    params:
        outdir=lambda wc, output: str(Path(output.report).parent),
    threads: 4
    resources:
        mem_mb=8000,
        runtime=60,
    conda:
        "../envs/assembly.yaml"
    shell:
        "quast.py {input.assembly} -o {params.outdir} --labels {wildcards.sample} --threads {threads}"


# Post-QUAST length filter (>= min_contig_length). Short contigs are mostly
# partial genes and add noise to downstream AMR/taxonomy calls -- mirrors the
# original bash pipeline's reformat.sh step. The result is the single
# canonical assembly FASTA all downstream rules (taxonomy, AMR) consume.
rule filter_contigs:
    input:
        assembly=assembly_fasta,
    output:
        final="results/{sample}/evaluate/{sample}_final_assembly.fasta",
    params:
        min_len=config["assembly"]["min_contig_length"],
    resources:
        mem_mb=4000,
        runtime=30,
    conda:
        "../envs/assembly.yaml"
    shell:
        "reformat.sh in={input.assembly} out={output.final} minlength={params.min_len} overwrite=true"


# metaFlye's internal stage directories (00-assembly/ .. 40-polishing/) hold
# several full-genome-sized intermediate FASTAs/BAMs per sample -- on the smoke
# sample that's ~32 MB, but on real ONT metagenome samples it's tens of GB of
# pure scratch once assembly.fasta has been evaluated and filtered. Gated on
# both evaluate and filter_contigs (not just the checkpoint) so cleanup never
# runs until both downstream consumers have already read assembly.fasta.
# assembly.fasta itself, assembly_info.txt, and the graph files are kept --
# assembled_samples() (rules/assemble.smk) checks for assembly.fasta's
# existence, so deleting it here would make every sample look like a failed
# assembly on the next run.
rule cleanup_assembly:
    input:
        report="results/{sample}/evaluate/report.tsv",
        final="results/{sample}/evaluate/{sample}_final_assembly.fasta",
    output:
        # Flag lives under evaluate/, not assembly/ -- Snakemake forbids writing
        # an output inside a directory that's already tracked as another rule's
        # directory() output (the assemble checkpoint owns results/{sample}/assembly/).
        flag=touch("results/{sample}/evaluate/.cleanup.done"),
    params:
        assembly_dir=lambda wc: f"results/{wc.sample}/assembly",
    shell:
        """
        rm -rf {params.assembly_dir}/00-assembly \
               {params.assembly_dir}/10-consensus \
               {params.assembly_dir}/20-repeat \
               {params.assembly_dir}/30-contigger \
               {params.assembly_dir}/40-polishing \
               {params.assembly_dir}/flye.log
        """


rule cleanup_assembly_all:
    input:
        lambda wildcards: expand(
            "results/{sample}/evaluate/.cleanup.done", sample=assembled_samples()
        ),


rule assembly_summary:
    input:
        reports=lambda wildcards: expand(
            "results/{sample}/evaluate/report.tsv", sample=assembled_samples()
        ),
    output:
        summary="results/evaluate/assembly_summary.tsv",
    conda:
        "../envs/assembly.yaml"
    shell:
        "python scripts/assembly_summary.py --input {input.reports} --output {output.summary}"


rule evaluate_all:
    input:
        lambda wildcards: expand(
            "results/{sample}/evaluate/report.tsv", sample=assembled_samples()
        ),
        lambda wildcards: expand(
            "results/{sample}/evaluate/{sample}_final_assembly.fasta",
            sample=assembled_samples(),
        ),
        rules.assembly_summary.output,
        # cleanup_intermediates defaults to true; set to false in config.yaml to
        # keep metaFlye's working directories around for debugging an assembly.
        rules.cleanup_assembly_all.input
        if config["assembly"].get("cleanup_intermediates", True)
        else [],
