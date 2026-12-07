# Clean Kraken2-direct call (no metaWRAP module). Per-read output is discarded
# (--output -) since only the .kreport is needed by Bracken and Krona; this avoids
# writing a second multi-GB per-read classification file for every sample.
rule kraken2:
    input:
        clean="results/{sample}/host_removal/{sample}_host_removed.fastq.gz",
    output:
        kreport="results/{sample}/taxonomy/{sample}.kreport",
        flag=touch("results/{sample}/taxonomy/.kraken2.done"),
    params:
        db=config["taxonomy"]["kraken2_db"],
    threads: config["taxonomy"]["threads"]
    resources:
        # The HPC Kraken2 database's hash.k2d is ~71 GB; Kraken2 loads the full hash table
        # into RAM, so mem_mb must comfortably exceed that.
        mem_mb=98304,
        runtime=240,
    conda:
        "../envs/taxonomy.yaml"
    shell:
        "kraken2 --use-names --gzip-compressed --db {params.db} --threads {threads} "
        "--output - --report {output.kreport} {input.clean}"


rule kraken2_all:
    input:
        expand("results/{sample}/taxonomy/{sample}.kreport", sample=SAMPLES),


# Bracken read length is a short-read parameter (kmer distribution at fixed length);
# HCT ONT reads are long (median 398 bp - 4.7 kb pre-trim, varying widely by sample).
# The HPC Kraken2 database actually ships 100/150/200/250-mer distributions, so 250 is the
# longest available -- an earlier version of this comment wrongly claimed 150 was.
# Even 250 is far below most samples' read lengths, so Bracken abundance on this data
# remains a compromise; see METHODS.md.
rule bracken:
    input:
        kreport="results/{sample}/taxonomy/{sample}.kreport",
    output:
        bracken="results/{sample}/taxonomy/{sample}.bracken.out",
        flag=touch("results/{sample}/taxonomy/.bracken.done"),
    params:
        db=config["taxonomy"]["kraken2_db"],
        read_len=config["taxonomy"]["bracken_read_length"],
        level=config["taxonomy"]["bracken_level"],
    conda:
        "../envs/taxonomy.yaml"
    shell:
        "bracken -d {params.db} -i {input.kreport} -o {output.bracken} "
        "-r {params.read_len} -l {params.level}"


rule bracken_all:
    input:
        expand("results/{sample}/taxonomy/{sample}.bracken.out", sample=SAMPLES),


# kreport2krona.py (KrakenTools) converts the Kraken2 report into ktImportText's
# tab-delimited "magnitude<TAB>lineage..." format, using taxon names directly so no
# separate NCBI taxonomy database download is needed.
rule krona:
    input:
        kreport="results/{sample}/taxonomy/{sample}.kreport",
    output:
        krona_text="results/{sample}/taxonomy/{sample}.krona",
        html="results/{sample}/taxonomy/kronagram.html",
    conda:
        "../envs/taxonomy.yaml"
    shell:
        """
        kreport2krona.py -r {input.kreport} -o {output.krona_text}
        ktImportText -o {output.html} {output.krona_text}
        """


rule krona_all:
    input:
        expand("results/{sample}/taxonomy/kronagram.html", sample=SAMPLES),


# Species abundance is read from the Kraken2 reports directly, NOT from Bracken --
# Bracken's k-mer distributions top out at 250 bp while this cohort's mean read lengths
# run 543 bp - 5,934 bp, so it would systematically over-correct (and most on the short,
# low-quality samples, which are disproportionately early timepoints). 78-97% of
# classified reads already land at species level without redistribution. See
# scripts/merge_kraken_reports.py. The bracken rule still runs and its per-sample output
# is retained for comparison; pass --from-bracken to build a matrix from it.
rule merge_kraken_reports:
    input:
        kreport=expand("results/{sample}/taxonomy/{sample}.kreport", sample=SAMPLES),
    output:
        matrix="results/taxonomy/species_abundance.tsv",
    conda:
        "../envs/taxonomy.yaml"
    shell:
        "python scripts/merge_kraken_reports.py --input {input.kreport} --output {output.matrix}"


# Assembly-level Kraken2 classification -- the second kraken2 sub-rule carried
# forward from Week 4 (see rules/taxonomy.smk history), now that rules/assemble.smk
# defines {sample}_final_assembly.fasta. No --gzip-compressed flag here: unlike the
# ONT-reads kraken2 rule above, the input is an uncompressed FASTA, not .fastq.gz.
# Only samples that passed assembled_samples() (rules/assemble.smk) get this rule,
# so assemblies that failed or produced no contigs are skipped rather than crashing.
rule kraken2_assembly:
    input:
        assembly="results/{sample}/evaluate/{sample}_final_assembly.fasta",
    output:
        kreport="results/{sample}/taxonomy/{sample}_assembly.kreport",
        flag=touch("results/{sample}/taxonomy/.kraken2_assembly.done"),
    params:
        db=config["taxonomy"]["kraken2_db"],
    threads: config["taxonomy"]["threads"]
    resources:
        mem_mb=98304,
        runtime=60,
    conda:
        "../envs/taxonomy.yaml"
    shell:
        "kraken2 --use-names --db {params.db} --threads {threads} "
        "--output - --report {output.kreport} {input.assembly}"


rule kraken2_assembly_all:
    input:
        lambda wildcards: expand(
            "results/{sample}/taxonomy/{sample}_assembly.kreport",
            sample=assembled_samples(),
        ),


rule taxonomy_all:
    input:
        rules.bracken_all.input,
        rules.krona_all.input,
        rules.merge_kraken_reports.output,
        rules.kraken2_assembly_all.input,
