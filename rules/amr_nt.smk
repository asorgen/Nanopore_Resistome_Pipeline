from pathlib import Path

# Nucleotide-level AMR annotation directly on the filtered assembly. Complements
# rules/amr_aa.smk's protein-level approach (Prodigal -> AMRFinder+/RGI) -- running
# both increases sensitivity (a gene one tool's translated search misses can still
# turn up in the other) and gives cross-tool corroboration. See scripts/merge_amr.py
# and the "Why AMRFinder+ AND RGI" design note in the TaskNote.
#
# Only samples with a non-empty assembly get these rules (assembled_samples(),
# defined in rules/assemble.smk), matching the kraken2_assembly pattern in
# rules/taxonomy.smk.


rule amrfinder_nt:
    input:
        assembly="results/{sample}/evaluate/{sample}_final_assembly.fasta",
    output:
        tsv="results/{sample}/amr_nt/{sample}.amrfinder.tsv",
    threads: config["amr"]["threads"]
    resources:
        # Untuned placeholder -- AMRFinder+'s bundled database is a few hundred MB
        # (unlike Kraken2's DB, it isn't loaded wholesale into RAM), so this should
        # be generous. Tune via sacct on the first real run, per the assemble/kraken2
        # precedent in this repo.
        mem_mb=16000,
        runtime=120,
    conda:
        "../envs/amr.yaml"
    shell:
        "amrfinder --threads {threads} -n {input.assembly} -o {output.tsv}"


rule amrfinder_nt_all:
    input:
        lambda wildcards: expand(
            "results/{sample}/amr_nt/{sample}.amrfinder.tsv", sample=assembled_samples()
        ),


# `rgi load --card_json` alone only refreshes card.json; it does NOT rebuild the
# BLAST/DIAMOND protein reference `rgi main` actually aligns against. If that
# reference is stale relative to card.json (a real, previously-hit failure mode --
# see the 2026-06-10 RGI Issue 2b writeup), every hit resolves to a model ID absent
# from the loaded json and gets silently dropped, producing 0 ARGs with no error.
# --local on both `rgi load` and `rgi main` builds a self-contained localDB/ in the
# run dir from card_database_v4.0.1.fasta, avoiding both the stale-reference problem
# and cross-job clobbering of the shared package DB.
rule rgi_nt:
    input:
        assembly="results/{sample}/evaluate/{sample}_final_assembly.fasta",
    output:
        txt="results/{sample}/amr_nt/{sample}.rgi.txt",
    params:
        # --local builds localDB/ in the current working directory; `cd` into a
        # per-sample rundir first so parallel SLURM jobs for different samples don't
        # clobber each other's localDB/. The assembly path must be made absolute
        # before that `cd` since it's given as relative-to-repo-root.
        rundir=lambda wc: f"results/{wc.sample}/amr_nt",
        assembly_abs=lambda wc, input: str(Path(input.assembly).resolve()),
        card_db=config["amr"]["card_db"],
    threads: config["amr"]["threads"]
    resources:
        mem_mb=32000,
        runtime=360,
    conda:
        "../envs/amr.yaml"
    shell:
        """
        cd {params.rundir}
        rgi load --card_json {params.card_db}/card.json \
                  --card_annotation {params.card_db}/card_database_v4.0.1.fasta --local
        rgi main -i {params.assembly_abs} -t contig -o {wildcards.sample}.rgi \
                  --local --clean -n {threads}
        """


rule rgi_nt_all:
    input:
        lambda wildcards: expand(
            "results/{sample}/amr_nt/{sample}.rgi.txt", sample=assembled_samples()
        ),


# Locus-based reconciliation only works within a track where both tools consume the
# same externally-assigned ORF ids (true for amr_aa's Prodigal-numbered proteins --
# see rules/amr_aa.smk). Here, AMRFinder+'s `-n` mode assigns its own blastx-internal
# "Protein id" and RGI's `-t contig` mode independently runs its own Prodigal call on
# the raw contig -- the two id spaces don't correspond to the same locus numbering, so
# merge_amr.py's same-locus disagreement report will typically come back empty for this
# track (not a bug: a real limitation of comparing two independently-called ORF sets
# without genomic-coordinate overlap matching, which is out of scope here). The gene x
# sample matrix itself is still valid and useful.
rule merge_amr_nt:
    input:
        amrfinder=lambda wildcards: expand(
            "results/{sample}/amr_nt/{sample}.amrfinder.tsv", sample=assembled_samples()
        ),
        rgi=lambda wildcards: expand(
            "results/{sample}/amr_nt/{sample}.rgi.txt", sample=assembled_samples()
        ),
    output:
        matrix="results/amr/nt_gene_matrix.tsv",
        disagreements="results/amr/nt_disagreements.tsv",
    conda:
        "../envs/amr.yaml"
    shell:
        "python scripts/merge_amr.py --amrfinder {input.amrfinder} --rgi {input.rgi} "
        "--output {output.matrix} --disagreements {output.disagreements}"


rule amr_nt_all:
    input:
        rules.amrfinder_nt_all.input,
        rules.rgi_nt_all.input,
        rules.merge_amr_nt.output,
