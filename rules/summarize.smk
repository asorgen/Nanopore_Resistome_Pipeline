# Python aggregation layer: replaces pipeline_summary.sh. Consumes per-sample QC,
# taxonomy, assembly, and AMR outputs from every upstream stage and produces one
# tidy TSV per results type (results/summary/), then generates the publication
# figures those tables feed. QC uses SAMPLES (every sample gets read QC even if
# assembly/AMR are skipped); assembly/AMR inputs use assembled_samples(), matching
# rules/evaluate.smk and rules/amr_nt.smk/amr_aa.smk.


rule summarize:
    input:
        qc=expand("results/{sample}/qc/qc_summary.tsv", sample=SAMPLES),
        bracken=expand("results/{sample}/taxonomy/{sample}.bracken.out", sample=SAMPLES),
        quast=lambda wildcards: expand(
            "results/{sample}/evaluate/report.tsv", sample=assembled_samples()
        ),
        amr_nt_amrfinder=lambda wildcards: expand(
            "results/{sample}/amr_nt/{sample}.amrfinder.tsv", sample=assembled_samples()
        ),
        amr_nt_rgi=lambda wildcards: expand(
            "results/{sample}/amr_nt/{sample}.rgi.txt", sample=assembled_samples()
        ),
        amr_aa_amrfinder=lambda wildcards: expand(
            "results/{sample}/amr_aa/{sample}.amrfinder.tsv", sample=assembled_samples()
        ),
        amr_aa_rgi=lambda wildcards: expand(
            "results/{sample}/amr_aa/{sample}.rgi.txt", sample=assembled_samples()
        ),
    output:
        qc=report("results/summary/qc_summary.tsv", category="QC"),
        species="results/summary/species_abundance.tsv",
        assembly="results/summary/assembly_summary.tsv",
        matrix="results/summary/amr_gene_matrix.tsv",
        disagreements="results/summary/amr_disagreements.tsv",
    conda:
        "../envs/viz.yaml"
    shell:
        """
        python scripts/summarize.py \
            --qc {input.qc} \
            --bracken {input.bracken} \
            --quast {input.quast} \
            --amr-nt-amrfinder {input.amr_nt_amrfinder} \
            --amr-nt-rgi {input.amr_nt_rgi} \
            --amr-aa-amrfinder {input.amr_aa_amrfinder} \
            --amr-aa-rgi {input.amr_aa_rgi} \
            --outdir results/summary
        """


rule plot_amr_heatmap:
    input:
        matrix="results/summary/amr_gene_matrix.tsv",
    output:
        png=report("results/figures/amr_heatmap.png", category="AMR"),
        svg="results/figures/amr_heatmap.svg",
    conda:
        "../envs/viz.yaml"
    shell:
        "python scripts/plot_amr_heatmap.py --matrix {input.matrix} --png {output.png} --svg {output.svg}"


rule plot_taxonomy:
    input:
        species="results/summary/species_abundance.tsv",
    output:
        png=report("results/figures/taxonomy_stacked_bar.png", category="Taxonomy"),
        svg="results/figures/taxonomy_stacked_bar.svg",
    conda:
        "../envs/viz.yaml"
    shell:
        "python scripts/plot_taxonomy.py --matrix {input.species} --png {output.png} --svg {output.svg}"


rule plot_assembly_stats:
    input:
        assembly="results/summary/assembly_summary.tsv",
    output:
        png="results/figures/assembly_stats.png",
    conda:
        "../envs/viz.yaml"
    shell:
        "python scripts/plot_assembly_stats.py --summary {input.assembly} --png {output.png}"


rule summarize_all:
    input:
        rules.summarize.output,
        rules.plot_amr_heatmap.output,
        rules.plot_taxonomy.output,
        rules.plot_assembly_stats.output,