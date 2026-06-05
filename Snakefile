configfile: "config/config.yaml"

include: "rules/common.smk"
include: "rules/pre_qc.smk"
include: "rules/trim.smk"
include: "rules/host_removal.smk"


rule all:
    input:
        rules.host_removal_all.input,
        rules.parse_qc_all.input,
