#!/bin/bash

set -euo pipefail

BAMDIR=/kuhpc/work/eeb/n873s703/TRAP_seq_spike_5b/bam_single
OUTDIR=/kuhpc/work/eeb/n873s703/TRAP_seq_spike_5b/non_ecoli_reads

mkdir -p "${OUTDIR}"

shopt -s nullglob
BAMS=("${BAMDIR}"/*.sorted.bam)
if [ ${#BAMS[@]} -eq 0 ]; then
    echo "ERROR: no BAM files found in ${BAMDIR}" >&2
    exit 1
fi

for BAM in "${BAMS[@]}"
do

    SAMPLE=$(basename "${BAM}" .sorted.bam)

    echo "======================================"
    echo "Extracting unmapped reads: ${SAMPLE}"
    echo "======================================"

    samtools fastq \
        -f 4 \
        "${BAM}" \
        | gzip > "${OUTDIR}/${SAMPLE}_unmapped.fastq.gz"

    echo "${SAMPLE} finished"

done

echo "All unmapped reads extracted."
