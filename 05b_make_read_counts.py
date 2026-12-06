#!/usr/bin/env python3
"""
Build TRAP_read_counts.tsv, the input of 06_normalized_Plots_TRAP_products.py.

This step was not in the repository. It is a reconstruction from the column names
that script 06 expects (Sample, TR1_reads, TR2_reads, Combined_E_coli_coverage),
so check that it reproduces the table used for the paper before relying on it.

What it assumes
---------------
* One library = the R1 and R2 files that share a name up to the _R1/_R2 tag.
* TR1_reads / TR2_reads = number of reads with Class TR1 / TR2 in the output of
  main_2.py, added over the mates selected with --mates (default: both).
  Reads with Class "same" or "NA" are not counted.
* Combined_E_coli_coverage = mean E. coli depth from 03ecoli_coverage.sh, added
  over the same mates.

Because counts and coverage are taken from the same mates, the ratio that script
06 computes (reads per 1x E. coli coverage) is the same whether one or both mates
are used, apart from differences between the mates themselves.

Example
-------
python3 05b_make_read_counts.py \\
    --results_dir TRAP_reads_results \\
    --coverage ecoli_coverage/ecoli_coverage.tsv \\
    --out TRAP_read_counts.tsv
"""

import argparse
import csv
import glob
import os
import re
import sys
from collections import defaultdict

# suffixes added by scripts 01 (_trimmed), 04 (_unmapped) and 01b (_products)
PIPELINE_SUFFIXES = ("_unmapped", "_trimmed", "_products")
MATE_TAG = re.compile(r"^(?P<library>.+?)_(?P<mate>R[12])(?:_\d{3})?$")


def split_name(name):
    """'lew_1_S5_L001_R1_001_trimmed_unmapped' -> ('lew_1_S5_L001', 'R1')"""
    stripped = True
    while stripped:
        stripped = False
        for suffix in PIPELINE_SUFFIXES:
            if name.endswith(suffix):
                name = name[: -len(suffix)]
                stripped = True
    match = MATE_TAG.match(name)
    if match:
        return match.group("library"), match.group("mate")
    return name, "NA"


def class_counts(results_file):
    """Count the Class column of a main_2.py results table (old or new format)."""
    counts = defaultdict(int)
    with open(results_file, newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader)
        if "Class" not in header:
            sys.exit(f"ERROR: no Class column in {results_file}")
        class_col = header.index("Class")
        for fields in reader:
            if len(fields) > class_col:
                counts[fields[class_col].strip()] += 1
    return counts


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--results_dir", required=True, nargs="+",
                        help="Directory (or directories) holding the *_results.tsv files written by main_2.py")
    parser.add_argument("--coverage", default=None,
                        help="ecoli_coverage.tsv written by 03ecoli_coverage.sh or run_trap_pipeline.sh. "
                             "Leave it out for libraries without a spike-in; the coverage column is then NA")
    parser.add_argument("--out", default="TRAP_read_counts.tsv",
                        help="Output table (default: TRAP_read_counts.tsv)")
    parser.add_argument("--mates", choices=["both", "R1", "R2"], default="both",
                        help="Which mates to add up for both the read counts and the coverage (default: both)")
    args = parser.parse_args()

    wanted = {"R1", "R2", "NA"} if args.mates == "both" else {args.mates}

    # ---- TRAP product counts per library and mate
    reads = defaultdict(dict)
    for directory in args.results_dir:
        files = sorted(glob.glob(os.path.join(directory, "*_results.tsv")))
        if not files:
            sys.exit(f"ERROR: no *_results.tsv files in {directory}")
        for results_file in files:
            name = os.path.basename(results_file)[: -len("_results.tsv")]
            library, mate = split_name(name)
            if mate in reads[library]:
                sys.exit(f"ERROR: two result files for library {library}, mate {mate}; "
                         "give each results directory only once")
            reads[library][mate] = class_counts(results_file)

    # ---- E. coli coverage per library and mate
    coverage = defaultdict(dict)
    if args.coverage:
        with open(args.coverage, newline="") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                library, mate = split_name(row["Sample"])
                coverage[library][mate] = float(row["Mean_Ecoli_Coverage"])

    # ---- combine
    rows = []
    for library in sorted(reads):
        mates = sorted(m for m in reads[library] if m in wanted)
        if not mates:
            print(f"WARNING: {library} has no {args.mates} results; skipped", file=sys.stderr)
            continue
        missing = [m for m in mates if m not in coverage.get(library, {})] if args.coverage else []
        if missing:
            sys.exit(f"ERROR: no E. coli coverage for {library} mate(s) {', '.join(missing)} in {args.coverage}")
        rows.append({
            "Sample": library,
            "TR1_reads": sum(reads[library][m]["TR1"] for m in mates),
            "TR2_reads": sum(reads[library][m]["TR2"] for m in mates),
            "Combined_E_coli_coverage": sum(coverage[library][m] for m in mates) if args.coverage else "NA",
            "same_reads": sum(reads[library][m]["same"] for m in mates),
            "NA_reads": sum(reads[library][m]["NA"] for m in mates),
            "Mates": "+".join(mates),
        })

    if not rows:
        sys.exit("ERROR: nothing to write")

    with open(args.out, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(f"Wrote {len(rows)} libraries to {args.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
