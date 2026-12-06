#!/usr/bin/env python3
"""
Extract TRAP products that are flanked by BOTH primers.

An alternative to 01trimming_primeradopter.sh + 04extract_non_ecoli_reads.sh for
getting the reads that go into main_2.py. A read is kept only if it has the
structure of a TRAP amplicon:

    read from the forward side:  forward primer | product | reverse primer, reverse complement | adapter
    read from the reverse side:  reverse primer | product | forward primer, reverse complement | adapter

and only the product is written out. The primers default to TS21 (forward) and
HisPR (reverse); give your own with --forward_primer and --reverse_primer.
Differences from the bbduk route:

* Both primers are required. With bbduk one primer hit anywhere was enough to
  shorten a read, so adapter read-through and other non-amplicon reads could
  reach main_2.py.
* A primer that is truncated at its 5' end (a shorter oligo) is accepted: at
  the start of the read as a suffix of the primer, and at the 3' side as a prefix
  of the reverse-complemented primer that is followed directly by the sequencing
  adapter (or by the end of the read). bbduk needs a full 31-mer of HisPR at the
  3' side, so those reads stayed long and were dropped by the 96 bp length filter.
* Nothing is dropped for being short; the length is left to main_2.py.

Reads are processed one file at a time (R1 and R2 separately, as in the other
scripts). The E. coli coverage (steps 2 and 3) is not affected by this script.

Example
-------
python3 01b_extract_products.py lew_1_S5_L001_R1_001.fastq.gz \\
    --out products/lew_1_S5_L001_R1_001_products.fastq.gz
"""

import argparse
import gzip
import sys

TS21 = "GACAATCCGTCGAGCAGAGTT"
HISPR = "CCGAATTCAAACCTGAAACCTGAAACCTGAAACC"
ADAPTER = "AGATCGGAAGAGC"

_COMP = str.maketrans("ACGTN", "TGCAN")


def revcomp(seq):
    return seq.translate(_COMP)[::-1]


def mismatches(a, b):
    """Number of positions at which two equally long strings differ."""
    return sum(map(str.__ne__, a, b))


def find_5prime(read, primer, min_len, max_err):
    """
    Length of the primer (or of a 5'-truncated primer) at the start of the read.
    Tries the full primer first, then ever shorter suffixes. Returns 0 if none fits.
    """
    for n in range(min(len(primer), len(read)), min_len - 1, -1):
        if mismatches(read[:n], primer[-n:]) <= int(n * max_err):
            return n
    return 0


def find_3prime(read, start, primer_rc, adapter, min_len, max_err):
    """
    Position and length of the reverse-complemented primer after the product.

    A full-length primer may sit anywhere after `start`. A shorter piece (the
    primer oligo was truncated at its 5' end, which is the 3' end here) counts
    only if it is followed directly by the sequencing adapter or runs to the end
    of the read. Of all candidates the one with the fewest mismatches is taken,
    and among equals the leftmost. Returns (position, length) or (-1, 0).
    """
    # every candidate start shares a 6-mer with the first 12 bases of the primer
    seeds = ((0, primer_rc[0:6]), (6, primer_rc[6:12]))
    positions = set()
    for offset, seed in seeds:
        i = read.find(seed, start + offset)
        while i != -1:
            positions.add(i - offset)
            i = read.find(seed, i + 1)

    best = None
    for j in sorted(positions):
        if j < start:
            continue
        available = len(read) - j
        for k in range(min(len(primer_rc), available), min_len - 1, -1):
            if k < len(primer_rc):
                tail = read[j + k:j + k + len(adapter)]
                # allow one mismatch in the adapter per 6 bases; an empty tail is the read end
                if tail and mismatches(tail, adapter[:len(tail)]) > len(tail) // 6:
                    continue
            err = mismatches(read[j:j + k], primer_rc[:k])
            if err <= int(k * max_err):
                if best is None or err < best[0]:
                    best = (err, j, k)
                break  # the longest piece that fits at this position
    if best is None:
        return -1, 0
    return best[1], best[2]


def extract(read, min_primer=12, max_err=0.1, adapter=ADAPTER, forward=TS21, reverse=HISPR):
    """
    Returns (side, product_start, product_end, len_5prime, len_3prime), or None if
    the read does not have both primers. side is 'forward' (the read starts with
    the forward primer) or 'reverse' (it starts with the reverse primer).
    """
    for side, p5, p3 in (("forward", forward, revcomp(reverse)), ("reverse", reverse, revcomp(forward))):
        n = find_5prime(read, p5, min_primer, max_err)
        if not n:
            continue
        j, k = find_3prime(read, n, p3, adapter, min_primer, max_err)
        if j >= 0:
            return side, n, j, n, k
    return None


def open_text(path, mode):
    return gzip.open(path, mode + "t") if path.endswith(".gz") else open(path, mode)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("fastq", help="Raw FASTQ file (.gz or plain), one mate")
    parser.add_argument("--out", required=True, help="Output FASTQ with the products (.gz or plain)")
    parser.add_argument("--forward_primer", default=TS21,
                        help="Forward (substrate) primer, 5' to 3' (default: TS21, %(default)s)")
    parser.add_argument("--reverse_primer", default=HISPR,
                        help="Reverse primer, 5' to 3' (default: HisPR, %(default)s)")
    parser.add_argument("--min_primer", type=int, default=12,
                        help="Shortest piece of a primer that is accepted (default: 12)")
    parser.add_argument("--max_error", type=float, default=0.1,
                        help="Mismatches allowed in a primer, as a fraction of its length (default: 0.1)")
    parser.add_argument("--adapter", default=ADAPTER,
                        help="Start of the sequencing adapter that follows the amplicon (default: %(default)s)")
    args = parser.parse_args()

    forward = args.forward_primer.upper()
    reverse = args.reverse_primer.upper()
    for name, primer in (("--forward_primer", forward), ("--reverse_primer", reverse)):
        if set(primer) - set("ACGT"):
            sys.exit(f"ERROR: {name} must consist of A, C, G and T")
        if len(primer) < args.min_primer:
            sys.exit(f"ERROR: {name} is shorter than --min_primer ({args.min_primer})")

    counts = {"reads": 0, "both_primers": 0, "forward": 0, "reverse": 0, "empty_product": 0, "written": 0}
    with open_text(args.fastq, "r") as fin, open_text(args.out, "w") as fout:
        while True:
            header = fin.readline()
            if not header:
                break
            seq = fin.readline().rstrip("\n")
            fin.readline()
            qual = fin.readline().rstrip("\n")
            counts["reads"] += 1
            hit = extract(seq.upper(), args.min_primer, args.max_error, args.adapter, forward, reverse)
            if hit is None:
                continue
            side, a, b, n5, n3 = hit
            counts["both_primers"] += 1
            counts[side] += 1
            if b == a:
                counts["empty_product"] += 1  # primer dimer: nothing between the primers
                continue
            name = header[1:].split()[0]
            fout.write(f"@{name} side={side} primer5={n5} primer3={n3}\n{seq[a:b]}\n+\n{qual[a:b]}\n")
            counts["written"] += 1

    print("\t".join(counts))
    print("\t".join(str(v) for v in counts.values()))
    print(f"{counts['both_primers']} of {counts['reads']} reads have both primers "
          f"({counts['forward']} from the forward-primer side, {counts['reverse']} from the reverse-primer side); "
          f"{counts['empty_product']} have nothing between the primers; {counts['written']} products written",
          file=sys.stderr)


if __name__ == "__main__":
    main()
