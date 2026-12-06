#!/bin/bash

set -euo pipefail

BAMDIR=/kuhpc/work/eeb/n873s703/TRAP_seq_spike_5b/bam_single
OUTDIR=/kuhpc/work/eeb/n873s703/TRAP_seq_spike_5b/ecoli_coverage

mkdir -p "${OUTDIR}"

echo -e "Sample\tMean_Ecoli_Coverage" > "${OUTDIR}/ecoli_coverage.tsv"


shopt -s nullglob
BAMS=("${BAMDIR}"/*.sorted.bam)
if [ ${#BAMS[@]} -eq 0 ]; then
    echo "ERROR: no BAM files found in ${BAMDIR}" >&2
    exit 1
fi

for BAM in "${BAMS[@]}"
do

    SAMPLE=$(basename "${BAM}" .sorted.bam)

    echo "Processing ${SAMPLE}"

    # mean depth over every reference position (-aa includes zero-depth positions)
    COVERAGE=$(samtools depth -aa "${BAM}" | \
    awk '{sum+=$3; count+=1} END {if (count == 0) {print "ERROR: samtools depth returned no positions" > "/dev/stderr"; exit 1} print sum/count}')

    echo -e "${SAMPLE}\t${COVERAGE}" >> "${OUTDIR}/ecoli_coverage.tsv"

done
