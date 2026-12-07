#!/bin/bash

############################################################
# Run TRAP product decomposition on VER non-E. coli reads
############################################################

set -uo pipefail

# Use the main_2.py that sits next to this script (the copy in this repository),
# not a copy in another project directory. Under sbatch the script is run from a
# spool copy, so set PYTHON_SCRIPT=/path/to/main_2.py in the environment there.
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PYTHON_SCRIPT="${PYTHON_SCRIPT:-${SCRIPT_DIR}/main_2.py}"
if [ ! -f "${PYTHON_SCRIPT}" ]; then
    echo "ERROR: cannot find main_2.py at ${PYTHON_SCRIPT}; set PYTHON_SCRIPT=/path/to/main_2.py" >&2
    exit 1
fi

INPUT_DIR=/kuhpc/work/eeb/n873s703/TRAP_seq_spike_5b/non_ecoli_reads

OUTPUT_DIR=/kuhpc/work/eeb/n873s703/TRAP_seq_spike_5b/TRAP_reads_results/VER

mkdir -p "${OUTPUT_DIR}"

FAILED=0


shopt -s nullglob
FASTQS=("${INPUT_DIR}"/ver_*.fastq.gz)
if [ ${#FASTQS[@]} -eq 0 ]; then
    echo "ERROR: no FASTQ files matching ${INPUT_DIR}/ver_*.fastq.gz" >&2
    exit 1
fi

for FASTQ in "${FASTQS[@]}"
do

    SAMPLE=$(basename "${FASTQ}" .fastq.gz)

    echo "=========================================="
    echo "Processing ${SAMPLE}"
    echo "=========================================="

    if python3 "${PYTHON_SCRIPT}" \
        "${FASTQ}" \
        --output_name "${OUTPUT_DIR}/${SAMPLE}" \
        --max_seq_length 96 \
        --max_chunk_len 10 \
        --min_chunk_len 4 \
        --max_mutation 2
    then
        echo "${SAMPLE} finished successfully"
    else
        echo "ERROR processing ${SAMPLE}" >&2
        FAILED=$((FAILED + 1))
    fi

    echo

done


echo "=========================================="
echo "VER TRAP reads processed; samples that failed: ${FAILED}"
echo "Results saved in:"
echo "${OUTPUT_DIR}"
echo "=========================================="

# the banner used to say "All ... processed" even when samples had failed
[ "${FAILED}" -eq 0 ]
