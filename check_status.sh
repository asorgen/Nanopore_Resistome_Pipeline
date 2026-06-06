#!/bin/bash
# Check completion status of pipeline steps per sample.
# Usage:
#   bash check_status.sh                    # all samples
#   bash check_status.sh D00001PRE          # one sample
#   bash check_status.sh --thorough         # all samples + gzip integrity check on .gz outputs
#   bash check_status.sh --thorough D00001PRE
#
# To add a new step: add an entry to the STEPS array and a case block in get_flag() and get_gz().

SAMPLES=$(tail -n+2 config/Duke_ONT_Samples.tsv | cut -f1)
STEPS="nanoplot trim host_removal parse_qc"
THOROUGH=false
FILTER=""

for arg in "$@"; do
    case $arg in
        --thorough) THOROUGH=true ;;
        *) FILTER=$arg ;;
    esac
done

get_flag() {
    local sample=$1 step=$2
    case $step in
        nanoplot)     echo "results/$sample/qc/nanoplot/.done" ;;
        trim)         echo "results/$sample/trim/.done" ;;
        host_removal) echo "results/$sample/host_removal/.done" ;;
        parse_qc)     echo "results/$sample/qc/.done" ;;
    esac
}

get_gz() {
    local sample=$1 step=$2
    case $step in
        trim)         echo "results/$sample/trim/${sample}_trimmed.fastq.gz" ;;
        host_removal) echo "results/$sample/host_removal/${sample}_host_removed.fastq.gz" ;;
    esac
}

check_step() {
    local sample=$1 step=$2
    local flag gz
    flag=$(get_flag "$sample" "$step")
    gz=$(get_gz "$sample" "$step")

    if [ ! -f "$flag" ]; then
        echo "MISSING"
    elif [ "$THOROUGH" = true ] && [ -n "$gz" ]; then
        gzip -t "$gz" 2>/dev/null && echo "OK" || echo "CORRUPT"
    else
        echo "OK"
    fi
}

print_sample() {
    local sample=$1
    echo "=== $sample ==="
    for step in $STEPS; do
        status=$(check_step "$sample" "$step")
        printf "  %-14s %s\n" "$step:" "$status"
    done
    echo
}

if [ -n "$FILTER" ]; then
    print_sample "$FILTER"
else
    for sample in $SAMPLES; do
        print_sample "$sample"
    done
fi
