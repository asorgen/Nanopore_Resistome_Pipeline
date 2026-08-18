from pathlib import Path

# Protein-level AMR annotation: Prodigal ORF prediction -> AMRFinder+ / RGI on the
# predicted proteins. Complements rules/amr_nt.smk's direct nucleotide search -- see
# that file's header comment for why both run. Simplified from the source bash script
# (5.5_AA_amr_assembly.sh): Bakta functional annotation and the custom
# 00_processgenes.py merge are out of scope here, superseded by scripts/merge_amr.py.


# -p meta: metagenome mode, doesn't need training data and handles fragmented
# assemblies better than single-genome mode -- standard choice for metagenomics.
rule prodigal:
    input:
        assembly="results/{sample}/evaluate/{sample}_final_assembly.fasta",
    output:
        faa="results/{sample}/amr_aa/{sample}_genes.faa",
    resources:
        mem_mb=8000,
        runtime=360,
    conda:
        "../envs/amr.yaml"
    shell:
        "prodigal -i {input.assembly} -a {output.faa} -p meta -q"


rule prodigal_all:
    input:
        lambda wildcards: expand(
            "results/{sample}/amr_aa/{sample}_genes.faa", sample=assembled_samples()
        ),


rule amrfinder_aa:
    input:
        faa="results/{sample}/amr_aa/{sample}_genes.faa",
    output:
        tsv="results/{sample}/amr_aa/{sample}.amrfinder.tsv",
    threads: config["amr"]["threads"]
    resources:
        mem_mb=16000,
        runtime=120,
    conda:
        "../envs/amr.yaml"
    shell:
        "amrfinder --threads {threads} -p {input.faa} -o {output.tsv}"


rule amrfinder_aa_all:
    input:
        lambda wildcards: expand(
            "results/{sample}/amr_aa/{sample}.amrfinder.tsv", sample=assembled_samples()
        ),


# RGI's protein search chokes on Prodigal's trailing '*' stop-codon marker, so it's
# stripped first (matches the source bash script). See rules/amr_nt.smk's rgi_nt
# comment for why `rgi load`/`rgi main` both use --local and run from a per-sample
# rundir (stale shared protein-reference DB -> silent 0-ARG failures; parallel-job
# localDB/ clobbering).
#
# Unlike amr_nt, RGI here is given the *same* Prodigal-numbered protein FASTA that
# AMRFinder+ also consumes (both read {sample}_genes.faa), so its ORF_ID values share
# a common locus-id space with AMRFinder+'s Protein id -- this is the track where
# merge_amr.py's same-locus disagreement matching actually finds matches.
rule rgi_aa:
    input:
        faa="results/{sample}/amr_aa/{sample}_genes.faa",
    output:
        clean_faa="results/{sample}/amr_aa/{sample}_genes_rgi.faa",
        txt="results/{sample}/amr_aa/{sample}.rgi.txt",
    params:
        rundir=lambda wc: f"results/{wc.sample}/amr_aa",
        card_db=config["amr"]["card_db"],
    threads: config["amr"]["threads"]
    resources:
        mem_mb=16000,
        runtime=120,
    conda:
        "../envs/amr.yaml"
    shell:
        """
        tr -d '*' < {input.faa} > {output.clean_faa}
        clean_faa_abs=$(realpath {output.clean_faa})
        cd {params.rundir}
        rgi load --card_json {params.card_db}/card.json \
                  --card_annotation {params.card_db}/card_database_v4.0.1.fasta --local
        rgi main -i "$clean_faa_abs" -t protein -o {wildcards.sample}.rgi \
                  --local --clean -n {threads}
        """


rule rgi_aa_all:
    input:
        lambda wildcards: expand(
            "results/{sample}/amr_aa/{sample}.rgi.txt", sample=assembled_samples()
        ),


rule merge_amr_aa:
    input:
        amrfinder=lambda wildcards: expand(
            "results/{sample}/amr_aa/{sample}.amrfinder.tsv", sample=assembled_samples()
        ),
        rgi=lambda wildcards: expand(
            "results/{sample}/amr_aa/{sample}.rgi.txt", sample=assembled_samples()
        ),
    output:
        matrix="results/amr/aa_gene_matrix.tsv",
        disagreements="results/amr/aa_disagreements.tsv",
    conda:
        "../envs/amr.yaml"
    shell:
        "python scripts/merge_amr.py --amrfinder {input.amrfinder} --rgi {input.rgi} "
        "--output {output.matrix} --disagreements {output.disagreements}"


rule amr_aa_all:
    input:
        rules.prodigal_all.input,
        rules.amrfinder_aa_all.input,
        rules.rgi_aa_all.input,
        rules.merge_amr_aa.output,
