#!/bin/bash
############################################################
# TRAPNGS pipeline in one command (updated route).
#
#   bash run_trap_pipeline.sh -i RAW_DIR -o OUT_DIR -r ecoli_K12_MG1655.fa
#
# For every *.fastq.gz in RAW_DIR (R1 and R2 as separate files):
#   1. E. coli spike-in coverage: primer trimming (bbduk), alignment
#      (bwa-mem2), mean depth (samtools). Same commands as scripts 01-03.
#   2. TRAP products: reads with both primers (01b_extract_products.py),
#      then TR1/TR2 classification (main_2.py, published settings).
# Then one table for all libraries (05b_make_read_counts.py).
#
# Needs bbduk.sh, bwa-mem2, samtools and python3 (with the packages in
# requirements.txt) on the PATH.
############################################################

set -euo pipefail

usage() {
    echo "Usage: bash $(basename "$0") -i RAW_DIR -o OUT_DIR -r ECOLI_FASTA [-t THREADS]"
    echo "  -i  folder with the raw reads, one *.fastq.gz per mate (names contain _R1 / _R2)"
    echo "  -o  output folder (created if missing)"
    echo "  -r  E. coli K-12 MG1655 reference FASTA (indexed with bwa-mem2 if the index is missing)"
    echo "  -t  threads for alignment and sorting (default: 8)"
    exit 1
}

RAW_DIR=""; OUT_DIR=""; REF=""; THREADS=8
while getopts "i:o:r:t:h" opt; do
    case "${opt}" in
        i) RAW_DIR=${OPTARG} ;;
        o) OUT_DIR=${OPTARG} ;;
        r) REF=${OPTARG} ;;
        t) THREADS=${OPTARG} ;;
        *) usage ;;
    esac
done
[ -n "${RAW_DIR}" ] && [ -n "${OUT_DIR}" ] && [ -n "${REF}" ] || usage

# the Python scripts that sit next to this one (under sbatch, set SCRIPT_DIR yourself:
# Slurm runs a spool copy of this file, which has no neighbours)
SCRIPT_DIR="${SCRIPT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"
for f in 01b_extract_products.py main_2.py 05b_make_read_counts.py; do
    if [ ! -f "${SCRIPT_DIR}/${f}" ]; then
        echo "ERROR: cannot find ${f} in ${SCRIPT_DIR}; set SCRIPT_DIR=/path/to/MimulusTERTevo" >&2
        exit 1
    fi
done
for tool in bbduk.sh bwa-mem2 samtools python3; do
    command -v "${tool}" > /dev/null || { echo "ERROR: ${tool} is not on the PATH" >&2; exit 1; }
done
python3 -c "import trviz, Bio" 2> /dev/null || { echo "ERROR: python3 cannot import trviz and Bio; run: pip install -r requirements.txt" >&2; exit 1; }
[ -s "${REF}" ] || { echo "ERROR: reference not found: ${REF}" >&2; exit 1; }

shopt -s nullglob
FASTQS=("${RAW_DIR}"/*.fastq.gz)
if [ ${#FASTQS[@]} -eq 0 ]; then
    echo "ERROR: no *.fastq.gz files in ${RAW_DIR}" >&2
    exit 1
fi

TRIM=${OUT_DIR}/trimmed_files
BAMS=${OUT_DIR}/bam_single
COVDIR=${OUT_DIR}/ecoli_coverage
PRODUCTS=${OUT_DIR}/products
RESULTS=${OUT_DIR}/TRAP_reads_results
LOGS=${OUT_DIR}/logs
mkdir -p "${TRIM}" "${BAMS}" "${COVDIR}" "${PRODUCTS}" "${RESULTS}" "${LOGS}"
SCRATCH_DIR=$(mktemp -d "${OUT_DIR}/tmp_run.XXXXXX")
trap 'rm -rf "${SCRATCH_DIR}"' EXIT

if [ ! -s "${REF}.0123" ] || [ ! -s "${REF}.bwt.2bit.64" ]; then
    echo "Indexing the reference with bwa-mem2"
    bwa-mem2 index "${REF}" > "${LOGS}/bwa_index.log" 2>&1
fi

# same meaning as in 01trimming_primeradopter.sh
MINLEN_LEFT=${MINLEN_LEFT:-10}
COVERAGE_TABLE=${COVDIR}/ecoli_coverage.tsv
echo -e "Sample\tMean_Ecoli_Coverage" > "${COVERAGE_TABLE}"

echo "Libraries found: ${#FASTQS[@]} files in ${RAW_DIR}"
for FASTQ in "${FASTQS[@]}"; do
    BASE=$(basename "${FASTQ}" .fastq.gz)
    echo "=========================================="
    echo "${BASE}"

    ########################################################
    # 1. E. coli coverage (as scripts 01, 02 and 03)
    ########################################################
    {
        bbduk.sh in="${FASTQ}" literal=GACAATCCGTCGAGCAGAGTT k=21 mink=8 ktrim=l \
            out="${SCRATCH_DIR}/t0.fq" hdist=3 rcomp=f minlen="${MINLEN_LEFT}" ow=t ordered=t
        bbduk.sh in="${SCRATCH_DIR}/t0.fq" literal=GGTTTCAGGTTTCAGGTTTCAGGTTTGAATTCGG k=31 ktrim=r \
            out="${SCRATCH_DIR}/t1.fq" hdist=3 rcomp=f minlen=1 ow=t ordered=t
        bbduk.sh in="${SCRATCH_DIR}/t1.fq" literal=CCGAATTCAAACCTGAAACCTGAAACCTGAAACC k=31 mink=12 ktrim=l \
            out="${SCRATCH_DIR}/t2.fq" hdist=3 rcomp=f minlen="${MINLEN_LEFT}" ow=t ordered=t
        bbduk.sh in="${SCRATCH_DIR}/t2.fq" literal=AACTCTGCTCGACGGATTGTC k=21 ktrim=r \
            out="${TRIM}/${BASE}_trimmed.fastq.gz" hdist=3 rcomp=f minlen=1 ow=t ordered=t
    } > "${LOGS}/${BASE}.bbduk.log" 2>&1
    rm -f "${SCRATCH_DIR}"/t?.fq

    BAM=${BAMS}/${BASE}_trimmed.sorted.bam
    bwa-mem2 mem -t "${THREADS}" "${REF}" "${TRIM}/${BASE}_trimmed.fastq.gz" 2> "${LOGS}/${BASE}.bwa.log" \
        | samtools sort -@ "${THREADS}" -T "${SCRATCH_DIR}/sort" -o "${BAM}" - 2>> "${LOGS}/${BASE}.sort.log"
    samtools index "${BAM}"
    COVERAGE=$(samtools depth -aa "${BAM}" | awk '{sum+=$3; count+=1} END {if (count == 0) exit 1; print sum/count}')
    echo -e "${BASE}_trimmed\t${COVERAGE}" >> "${COVERAGE_TABLE}"
    echo "  E. coli mean depth: ${COVERAGE}"

    ########################################################
    # 2. TRAP products: both primers required, then TR1/TR2
    ########################################################
    python3 "${SCRIPT_DIR}/01b_extract_products.py" "${FASTQ}" \
        --out "${PRODUCTS}/${BASE}_products.fastq.gz" \
        > "${PRODUCTS}/${BASE}_extract_stats.tsv" 2> "${LOGS}/${BASE}.extract.log"
    echo "  $(cat "${LOGS}/${BASE}.extract.log")"

    python3 "${SCRIPT_DIR}/main_2.py" "${PRODUCTS}/${BASE}_products.fastq.gz" \
        --output_name "${RESULTS}/${BASE}_products" \
        --max_seq_length 96 --max_chunk_len 10 --min_chunk_len 4 --max_mutation 2 \
        > "${LOGS}/${BASE}.main_2.log" 2>&1
    echo "  $(grep -m1 '^Sample=' "${LOGS}/${BASE}.main_2.log" | cut -d' ' -f2-)"
done

############################################################
# 3. One table for all libraries
############################################################
python3 "${SCRIPT_DIR}/05b_make_read_counts.py" --results_dir "${RESULTS}" \
    --coverage "${COVERAGE_TABLE}" --out "${OUT_DIR}/TRAP_read_counts.tsv"

echo "=========================================="
echo "Done. Read counts and coverage per library:"
cat "${OUT_DIR}/TRAP_read_counts.tsv"
echo
echo "Next, if the sample names contain car, lew and ver:"
echo "  python3 ${SCRIPT_DIR}/06_normalized_Plots_TRAP_products.py ${OUT_DIR}/TRAP_read_counts.tsv --outdir ${OUT_DIR}/plots"
