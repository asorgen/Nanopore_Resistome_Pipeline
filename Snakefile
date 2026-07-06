configfile: "config/config.yaml"

report: "report/workflow.rst"

include: "rules/common.smk"
include: "rules/pre_qc.smk"
include: "rules/trim.smk"
include: "rules/host_removal.smk"
include: "rules/assemble.smk"
include: "rules/evaluate.smk"
include: "rules/taxonomy.smk"
include: "rules/amr_nt.smk"
include: "rules/amr_aa.smk"
include: "rules/summarize.smk"


rule all:
    input:
        rules.host_removal_all.input,
        rules.parse_qc_all.input,
        rules.assemble_all.input,
        rules.evaluate_all.input,
        rules.taxonomy_all.input,
        rules.amr_nt_all.input,
        rules.amr_aa_all.input,
        rules.summarize_all.input,
