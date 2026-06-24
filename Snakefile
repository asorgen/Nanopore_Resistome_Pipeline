configfile: "config/config.yaml"

include: "rules/common.smk"
include: "rules/pre_qc.smk"
include: "rules/trim.smk"
include: "rules/host_removal.smk"
include: "rules/assemble.smk"
include: "rules/evaluate.smk"
include: "rules/taxonomy.smk"


rule all:
    input:
        rules.host_removal_all.input,
        rules.parse_qc_all.input,
        rules.assemble_all.input,
        rules.evaluate_all.input,
        rules.taxonomy_all.input,
