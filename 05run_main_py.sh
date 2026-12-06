#!/bin/bash

############################################################
# Run TRAP product decomposition on non-E. coli reads
############################################################

set -euo pipefail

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

OUTPUT_DIR=/kuhpc/work/eeb/n873s703/TRAP_seq_spike_5b/TRAP_reads_results

mkdir -p "${OUTPUT_DIR}"


shopt -s nullglob
FASTQS=("${INPUT_DIR}"/*.fastq.gz)
if [ ${#FASTQS[@]} -eq 0 ]; then
    echo "ERROR: no FASTQ files matching ${INPUT_DIR}/*.fastq.gz" >&2
    exit 1
fi

for FASTQ in "${FASTQS[@]}"
do

    SAMPLE=$(basename "${FASTQ}" .fastq.gz)

    echo "=========================================="
    echo "Processing ${SAMPLE}"
    echo "=========================================="

    python3 "${PYTHON_SCRIPT}" \
        "${FASTQ}" \
        --output_name "${OUTPUT_DIR}/${SAMPLE}" \
        --max_seq_length 96 \
        --max_chunk_len 10 \
        --min_chunk_len 4 \
        --max_mutation 2


    echo "${SAMPLE} finished"
    echo

done


echo "=========================================="
echo "All TRAP reads processed"
echo "Results saved in:"
echo "${OUTPUT_DIR}"
echo "=========================================="
