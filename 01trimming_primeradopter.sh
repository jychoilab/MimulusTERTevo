#!/bin/bash

# stop at the first failed command, so a failed bbduk step can never be followed
# by a step that reads a stale intermediate file from the previous sample
set -euo pipefail

indir=/kuhpc/work/jychoi/j186c375/MIMULUS/FASTQ/ILLUMINA/20260723_MSv2-PE150_NS-TRAP-15/NS-TRAP-15-Choi
outdir=/kuhpc/work/eeb/n873s703/TRAP_seq_spike_5b/trimmed_files

mkdir -p "${outdir}"

# bbduk drops reads shorter than minlen (default 10). Steps 2 and 4 set
# minlen=1 but steps 1 and 3 did not, so a read from the TS21 side whose product
# is shorter than 10 bp is dropped at step 3, while the read of the same product
# from the HisPR side is kept.
# MINLEN_LEFT=10 reproduces that published behaviour; run with MINLEN_LEFT=1
# to treat both orientations the same way.
MINLEN_LEFT=${MINLEN_LEFT:-10}

# Intermediate files go to a private scratch directory. They used to be written
# as tmp.fq/tmp1.fq/tmp2.fq in the current directory, so two runs started from
# the same directory overwrote each other's files.
tmpdir=$(mktemp -d "${outdir}/tmp_trim.XXXXXX")
trap 'rm -rf "${tmpdir}"' EXIT

shopt -s nullglob
fastqs=("${indir}"/*.fastq.gz)
if [ ${#fastqs[@]} -eq 0 ]; then
    echo "ERROR: no FASTQ files found in ${indir}" >&2
    exit 1
fi

# ordered=t on every bbduk call: bbduk is multithreaded and otherwise writes reads
# in a different order on every run, so two runs of this script never gave
# byte-identical files (the reads themselves are the same either way)
for fq in "${fastqs[@]}"
do
    base=$(basename "${fq}" .fastq.gz)

    # The library is not directional: R1 and R2 each hold reads that start from the
    # TS21 side and reads that start from the HisPR side, so every file gets all four steps.
    # 1) TS21 primer at the 5' end of reads that start from the TS21 side
    bbduk.sh in="${fq}" \
        literal=GACAATCCGTCGAGCAGAGTT \
        k=21 mink=8 ktrim=l \
        out="${tmpdir}/tmp.fq" hdist=3 rcomp=f minlen="${MINLEN_LEFT}" ow=t ordered=t

    # 2) reverse complement of the HisPR primer (and everything after it) at the 3' end of those reads
    bbduk.sh in="${tmpdir}/tmp.fq" \
        literal=GGTTTCAGGTTTCAGGTTTCAGGTTTGAATTCGG \
        k=31 ktrim=r \
        out="${tmpdir}/tmp1.fq" hdist=3 rcomp=f minlen=1 ow=t ordered=t

    # 3) HisPR primer at the 5' end of reads that start from the HisPR side
    bbduk.sh in="${tmpdir}/tmp1.fq" \
        literal=CCGAATTCAAACCTGAAACCTGAAACCTGAAACC \
        k=31 mink=12 ktrim=l \
        out="${tmpdir}/tmp2.fq" hdist=3 rcomp=f minlen="${MINLEN_LEFT}" ow=t ordered=t

    # 4) reverse complement of TS21 (and everything after it) at the 3' end of those reads
    bbduk.sh in="${tmpdir}/tmp2.fq" \
        literal=AACTCTGCTCGACGGATTGTC \
        k=21 ktrim=r \
        out="${outdir}/${base}_trimmed.fastq.gz" \
        hdist=3 rcomp=f minlen=1 ow=t ordered=t

    rm -f "${tmpdir}/tmp.fq" "${tmpdir}/tmp1.fq" "${tmpdir}/tmp2.fq"

    echo "${base} finished"

done
