configfile: "config/config.yaml"

include: "rules/common.smk"
include: "rules/pre_qc.smk"


rule all:
    input:
        rules.nanoplot_all.input,
