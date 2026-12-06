#!/bin/bash
############################################################
# TRAPNGS pipeline in one command (updated route).
#
#   bash run_trap_pipeline.sh -i RAW_DIR -o OUT_DIR -r ecoli_K12_MG1655.fa
#
# For every *.fastq.gz in RAW_DIR (R1 and R2 as separate files):
#   1. Spike-in coverage: primer trimming (bbduk), alignment to the spike-in
#      genome (bwa-mem2), mean depth (samtools). Same commands as scripts 01-03.
#   2. TRAP products: reads with both primers (01b_extract_products.py),
#      then classification by repeat type (main_2.py, published settings).
# Then one table for all libraries (05b_make_read_counts.py).
#
# The defaults are the primers (TS21, HisPR), repeats (TTTCGG, TTTCGGG) and
# spike-in (E. coli) of the Mimulus study. Use -f, -R and -m for other assays.
#
# Needs bbduk.sh, bwa-mem2, samtools and python3 (with the packages in
# requirements.txt) on the PATH.
############################################################

set -euo pipefail

usage() {
    echo "Usage: bash $(basename "$0") -i RAW_DIR -o OUT_DIR [-r SPIKEIN_FASTA] [-t THREADS] [-f FORWARD_PRIMER] [-R REVERSE_PRIMER] [-m \"MOTIF [MOTIF]\"] [-l MAX_PRODUCT]"
    echo "  -i  folder with the raw reads, one *.fastq.gz per mate (names contain _R1 / _R2)"
    echo "  -o  output folder (created if missing)"
    echo "  -r  spike-in reference FASTA, e.g. E. coli K-12 MG1655 (indexed with bwa-mem2 if the index is missing)"
    echo "      Leave it out if the libraries have no spike-in: products are then counted but not normalized"
    echo "  -t  threads for alignment and sorting (default: 8)"
    echo "  -f  forward (substrate) primer, 5' to 3' (default: TS21, ${FWD})"
    echo "  -R  reverse primer, 5' to 3' (default: HisPR, ${REV})"
    echo "  -m  one or two repeat units, in quotes (default: \"${MOTIFS}\")"
    echo "  -l  longest product to analyse, in bases (default: ${MAX_PRODUCT})"
    exit 1
}

RAW_DIR=""; OUT_DIR=""; REF=""; THREADS=8
FWD=GACAATCCGTCGAGCAGAGTT
REV=CCGAATTCAAACCTGAAACCTGAAACCTGAAACC
MOTIFS="AACCGA AACCCGA"
MAX_PRODUCT=96
while getopts "i:o:r:t:f:R:m:l:h" opt; do
    case "${opt}" in
        i) RAW_DIR=${OPTARG} ;;
        o) OUT_DIR=${OPTARG} ;;
        r) REF=${OPTARG} ;;
        t) THREADS=${OPTARG} ;;
        f) FWD=${OPTARG^^} ;;
        R) REV=${OPTARG^^} ;;
        m) MOTIFS=${OPTARG^^} ;;
        l) MAX_PRODUCT=${OPTARG} ;;
        *) usage ;;
    esac
done
[ -n "${RAW_DIR}" ] && [ -n "${OUT_DIR}" ] || usage

revcomp() { echo "$1" | rev | tr ACGT TGCA; }
FWD_RC=$(revcomp "${FWD}")
REV_RC=$(revcomp "${REV}")
# bbduk k-mer lengths: the whole primer, up to bbduk's limit of 31
K_FWD=$(( ${#FWD} < 31 ? ${#FWD} : 31 ))
K_REV=$(( ${#REV} < 31 ? ${#REV} : 31 ))
read -r -a MOTIF_ARRAY <<< "${MOTIFS}"

# the Python scripts that sit next to this one (under sbatch, set SCRIPT_DIR yourself:
# Slurm runs a spool copy of this file, which has no neighbours)
SCRIPT_DIR="${SCRIPT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"
for f in 01b_extract_products.py main_2.py 05b_make_read_counts.py; do
    if [ ! -f "${SCRIPT_DIR}/${f}" ]; then
        echo "ERROR: cannot find ${f} in ${SCRIPT_DIR}; set SCRIPT_DIR=/path/to/MimulusTERTevo" >&2
        exit 1
    fi
done
TOOLS=(python3)
if [ -n "${REF}" ]; then TOOLS+=(bbduk.sh bwa-mem2 samtools); fi   # only needed for the spike-in coverage
for tool in "${TOOLS[@]}"; do
    command -v "${tool}" > /dev/null || { echo "ERROR: ${tool} is not on the PATH" >&2; exit 1; }
done
python3 -c "import trviz, Bio" 2> /dev/null || { echo "ERROR: python3 cannot import trviz and Bio; run: pip install -r requirements.txt" >&2; exit 1; }
if [ -n "${REF}" ] && [ ! -s "${REF}" ]; then echo "ERROR: reference not found: ${REF}" >&2; exit 1; fi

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
mkdir -p "${PRODUCTS}" "${RESULTS}" "${LOGS}"
if [ -n "${REF}" ]; then mkdir -p "${TRIM}" "${BAMS}" "${COVDIR}"; fi
SCRATCH_DIR=$(mktemp -d "${OUT_DIR}/tmp_run.XXXXXX")
trap 'rm -rf "${SCRATCH_DIR}"' EXIT

if [ -z "${REF}" ]; then
    echo "No spike-in reference given (-r): products are counted but not normalized"
elif [ ! -s "${REF}.0123" ] || [ ! -s "${REF}.bwt.2bit.64" ]; then
    echo "Indexing the reference with bwa-mem2"
    bwa-mem2 index "${REF}" > "${LOGS}/bwa_index.log" 2>&1
fi

# same meaning as in 01trimming_primeradopter.sh
MINLEN_LEFT=${MINLEN_LEFT:-10}
COVERAGE_TABLE=${COVDIR}/ecoli_coverage.tsv
if [ -n "${REF}" ]; then echo -e "Sample\tMean_Ecoli_Coverage" > "${COVERAGE_TABLE}"; fi

echo "Libraries found: ${#FASTQS[@]} files in ${RAW_DIR}"
for FASTQ in "${FASTQS[@]}"; do
    BASE=$(basename "${FASTQ}" .fastq.gz)
    echo "=========================================="
    echo "${BASE}"

    ########################################################
    # 1. Spike-in coverage (as scripts 01, 02 and 03)
    ########################################################
    if [ -n "${REF}" ]; then
        {
            bbduk.sh in="${FASTQ}" literal="${FWD}" k="${K_FWD}" mink=8 ktrim=l \
                out="${SCRATCH_DIR}/t0.fq" hdist=3 rcomp=f minlen="${MINLEN_LEFT}" ow=t ordered=t
            bbduk.sh in="${SCRATCH_DIR}/t0.fq" literal="${REV_RC}" k="${K_REV}" ktrim=r \
                out="${SCRATCH_DIR}/t1.fq" hdist=3 rcomp=f minlen=1 ow=t ordered=t
            bbduk.sh in="${SCRATCH_DIR}/t1.fq" literal="${REV}" k="${K_REV}" mink=12 ktrim=l \
                out="${SCRATCH_DIR}/t2.fq" hdist=3 rcomp=f minlen="${MINLEN_LEFT}" ow=t ordered=t
            bbduk.sh in="${SCRATCH_DIR}/t2.fq" literal="${FWD_RC}" k="${K_FWD}" ktrim=r \
                out="${TRIM}/${BASE}_trimmed.fastq.gz" hdist=3 rcomp=f minlen=1 ow=t ordered=t
        } > "${LOGS}/${BASE}.bbduk.log" 2>&1
        rm -f "${SCRATCH_DIR}"/t?.fq

        BAM=${BAMS}/${BASE}_trimmed.sorted.bam
        bwa-mem2 mem -t "${THREADS}" "${REF}" "${TRIM}/${BASE}_trimmed.fastq.gz" 2> "${LOGS}/${BASE}.bwa.log" \
            | samtools sort -@ "${THREADS}" -T "${SCRATCH_DIR}/sort" -o "${BAM}" - 2>> "${LOGS}/${BASE}.sort.log"
        samtools index "${BAM}"
        COVERAGE=$(samtools depth -aa "${BAM}" | awk '{sum+=$3; count+=1} END {if (count == 0) exit 1; print sum/count}')
        echo -e "${BASE}_trimmed\t${COVERAGE}" >> "${COVERAGE_TABLE}"
        echo "  spike-in mean depth: ${COVERAGE}"
    fi

    ########################################################
    # 2. TRAP products: both primers required, then TR1/TR2
    ########################################################
    python3 "${SCRIPT_DIR}/01b_extract_products.py" "${FASTQ}" \
        --forward_primer "${FWD}" --reverse_primer "${REV}" \
        --out "${PRODUCTS}/${BASE}_products.fastq.gz" \
        > "${PRODUCTS}/${BASE}_extract_stats.tsv" 2> "${LOGS}/${BASE}.extract.log"
    echo "  $(cat "${LOGS}/${BASE}.extract.log")"

    python3 "${SCRIPT_DIR}/main_2.py" "${PRODUCTS}/${BASE}_products.fastq.gz" \
        --output_name "${RESULTS}/${BASE}_products" \
        --motifs "${MOTIF_ARRAY[@]}" --max_seq_length "${MAX_PRODUCT}" --max_mutation 2 \
        > "${LOGS}/${BASE}.main_2.log" 2>&1
    echo "  $(grep -m1 '^Sample=' "${LOGS}/${BASE}.main_2.log" | cut -d' ' -f2-)"
done

############################################################
# 3. One table for all libraries
############################################################
COUNT_ARGS=(--results_dir "${RESULTS}" --out "${OUT_DIR}/TRAP_read_counts.tsv")
if [ -n "${REF}" ]; then COUNT_ARGS+=(--coverage "${COVERAGE_TABLE}"); fi
python3 "${SCRIPT_DIR}/05b_make_read_counts.py" "${COUNT_ARGS[@]}"

echo "=========================================="
echo "Done. Read counts per library:"
cat "${OUT_DIR}/TRAP_read_counts.tsv"
if [ -n "${REF}" ]; then
    echo
    echo "Next, to normalize, test and plot by group (give the tags that tell your groups apart in the sample names):"
    echo "  python3 ${SCRIPT_DIR}/06_normalized_Plots_TRAP_products.py ${OUT_DIR}/TRAP_read_counts.tsv --groups TAG1,TAG2 --outdir ${OUT_DIR}/plots"
fi
