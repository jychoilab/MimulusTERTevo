import csv
from trviz.decomposer import Decomposer
from difflib import SequenceMatcher
import gzip
import sys
from Bio import SeqIO
import argparse

# example
# fastq_gz_file = "/kuhpc/work/jychoi/j186c375/MIMULUS/FASTQ/ILLUMINA/0251113_MSv2-n-PE150_SK-TRAP-6-Choi/SK-TRAP-6-Choi/LF10_TelPR_S1_L001_R1_001.fastq.gz"
# output_header = test_1
# max_chunk_len
# min_chunk_len


# fastq_gz_file = sys.argv[1]
# # default_motif=sys.argv[2] # number of bases we want to check
# output_header = sys.argv[2] if len(sys.argv) > 2 else "output_parse"


# # max_sequence_length, min and max chunk_len, and allowed_mutations are optional parameters 
# max_sequence_length = int(sys.argv[3]) if len(sys.argv) > 3 else 96
# # set defaults values if not provided
# max_chunk_len = int(sys.argv[4]) if len(sys.argv) > 4 else 10
# min_chunk_len = int(sys.argv[5]) if len(sys.argv) > 5 else 4
# # para allowed_mutations parameter (default 2)
# allowed_mutations = int(sys.argv[6]) if len(sys.argv) > 6 else 2

##### feb 24- adjust that to argsparse w flags

parser = argparse.ArgumentParser(description="Process trap product")
# by default always have
parser.add_argument("fastq_gz_file", help="Input FASTQ.gz file")
# optional - if the name too long leme know
parser.add_argument("--output_name", default="output_parse",help="Output file header (default: output_parse)")
parser.add_argument("--max_seq_length", type=int, default=96,help="Reads longer than this are skipped; reads of exactly this length are kept (default: 96)")
parser.add_argument("--motifs", nargs="+", default=["AACCGA", "AACCCGA"], metavar="MOTIF",
                    help="One or two repeat units to look for, on either strand (default: AACCGA AACCCGA, "
                         "the 6 bp and 7 bp Mimulus repeats). Reads closer to the first are called TR1, "
                         "reads closer to the second TR2. Two motifs must differ in length")
parser.add_argument("--max_chunk_len", type=int, default=None,help="A chunk must be shorter than this to be kept, i.e. the bound is exclusive (default: longest motif + 3, which is 10 for the default motifs)")
parser.add_argument("--min_chunk_len", type=int, default=None, help="A chunk must be longer than this to be kept, i.e. the bound is exclusive (default: shortest motif - 2, which is 4 for the default motifs)")
parser.add_argument("--max_mutation", type=int, default=2,help="Maximum differences from the motif for a chunk to be kept, inclusive (default: 2)")
parser.add_argument("--distance", choices=["difflib", "edit"], default="difflib",
                    help="How differences between a chunk and the motif are counted. "
                         "difflib (default) reproduces the published analysis; "
                         "edit uses the true minimum edit distance (Levenshtein)")
parser.add_argument("--min_repeats", type=int, default=1,
                    help="A read is assigned to TR1/TR2 only if at least this many chunks pass the filters "
                         "for that motif (default: 1, as published)")
parser.add_argument("--min_explained_frac", type=float, default=0.0,
                    help="A read is assigned to TR1/TR2 only if the chunks that pass the filters cover at "
                         "least this fraction of the read (default: 0, as published, i.e. no requirement)")
parser.add_argument("--qc_columns", action="store_true",
                    help="Append Read_length and one Explained_frac column per motif (Explained_frac_6bp and Explained_frac_7bp by default) after the Class column")
parser.add_argument("--verbose", action="store_true",
                    help="Print the per-read decomposition log (several lines per read; off by default)")

args = parser.parse_args()

# Access variables
fastq_gz_file = args.fastq_gz_file
output_header = args.output_name
max_sequence_length = args.max_seq_length
max_chunk_len = args.max_chunk_len
min_chunk_len = args.min_chunk_len
allowed_mutations = args.max_mutation
verbose = args.verbose
distance_mode = args.distance
min_repeats = args.min_repeats
min_explained_frac = args.min_explained_frac
qc_columns = args.qc_columns

include_chunks = True  # Always print all columns to TSV file

# List of motifs to examine (by default the 6 bp and 7 bp Mimulus repeats)
default_motifs = [m.upper() for m in args.motifs]
if len(default_motifs) > 2:
    sys.exit("ERROR: --motifs takes one or two motifs")
for m in default_motifs:
    if not m or set(m) - set("ACGT"):
        sys.exit(f"ERROR: motif {m!r} must consist of A, C, G and T")
    if m.count("A") == m.count("T"):
        # the strand of a read is told from its A and T counts, so the motif needs a majority of one
        sys.exit(f"ERROR: motif {m} has as many A as T; the strand of a read cannot be told from it")
if len(default_motifs) == 2 and len(default_motifs[0]) == len(default_motifs[1]):
    sys.exit("ERROR: two motifs of the same length are not supported (the output columns are named by motif length)")
if min_chunk_len is None:
    min_chunk_len = min(len(m) for m in default_motifs) - 2
if max_chunk_len is None:
    max_chunk_len = max(len(m) for m in default_motifs) + 3

# IDs of reads that contain a non-ACGT base (cannot be decomposed by TRviz)
invalid_reads = set()

def parse_fastq(fastq_file):
    sequences = []

    if fastq_file.endswith(".gz"):
        handle = gzip.open(fastq_file, "rt")
    else:
        handle = open(fastq_file, "r")

    with handle:
        for record in SeqIO.parse(handle, "fastq"):
            sequences.append((record.id, str(record.seq)))
    return sequences


def edit_mutations(chunk, motif):
    """
    Minimum edit distance (Levenshtein) between a chunk of the TRAP product and
    the perfect motif, with one label per edit. Used with --distance edit.

    Labels are written from the point of view of the product, all with the
    position in the motif (0-based):
        {pos}_S_{motif base}{product base}   substitution
        {pos}_D_{motif base}                 motif base missing from the product
        {pos}_I_{product base}               extra base in the product, before motif position pos
    """
    n, m = len(chunk), len(motif)
    # dist[i][j] = edit distance between chunk[:i] and motif[:j]
    dist = [[0] * (m + 1) for _ in range(n + 1)]
    for i in range(1, n + 1):
        dist[i][0] = i
    for j in range(1, m + 1):
        dist[0][j] = j
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            dist[i][j] = min(
                dist[i - 1][j - 1] + (chunk[i - 1] != motif[j - 1]),
                dist[i - 1][j] + 1,
                dist[i][j - 1] + 1,
            )

    # trace back one optimal alignment, preferring match/substitution
    mutations = []
    i, j = n, m
    while i > 0 or j > 0:
        if i > 0 and j > 0 and dist[i][j] == dist[i - 1][j - 1] + (chunk[i - 1] != motif[j - 1]):
            if chunk[i - 1] != motif[j - 1]:
                mutations.append(f"{j - 1}_S_{motif[j - 1]}{chunk[i - 1]}")
            i, j = i - 1, j - 1
        elif j > 0 and dist[i][j] == dist[i][j - 1] + 1:
            mutations.append(f"{j - 1}_D_{motif[j - 1]}")
            j -= 1
        else:
            mutations.append(f"{j}_I_{chunk[i - 1]}")
            i -= 1
    mutations.reverse()
    return mutations


def classify_mutation(a, b,chunk_index, total_chunks):
    """
    Classifies the type of mutation between the motif of interest and the TRAP product.
    inputs:
        a (str): chunk of the TRAP product (this is how the function is called).
        b (str): the perfect motif.
    
    then return list: A list of mutation descriptions (substitution, insertion, or deletion),
    written from the point of view of the product:
        {pos}_S_{motif base}{product base}   substitution
        {pos}_D_{motif bases}                motif base(s) missing from the product
        {pos}_I_{product base}               extra base in the product
    Positions for S and I are in the chunk, positions for D are in the motif.

    Note: difflib.SequenceMatcher is a longest-matching-block comparison, not a
    minimum edit distance. In a 'replace' block whose two sides differ in length
    only len(chunk side) changes are counted, so a chunk that is shorter than the
    motif at that point is under-counted.
    """
    if distance_mode == "edit":
        return edit_mutations(a, b)

    mutations = []
    s = SequenceMatcher(None, a, b)
    
    # Iterate through the opcodes to find mutation types
    # for opcode, a0, a1, b0, b1 in s.get_opcodes():
    #     if opcode == 'replace':
    #         mutations.append(f"Substitution: {a[a0:a1]} <= {b[b0:b1]} at pos {a0}")
    #     elif opcode == 'insert':
    #         mutations.append(f"Deletion: {b[b0:b1]} at pos {a0}")
    #     elif opcode == 'delete':
    #         mutations.append(f"Insertion: {a[a0:a1]} at pos {a0}")

    for opcode, a0, a1, b0, b1 in s.get_opcodes():
        # consider not doing this - so if mutation 
        # if chunk_index == 0 and a0 == 0:  # Mutation at the start of the first chunk
        #     continue
        # if chunk_index == total_chunks - 1 and b1 == len(b):  # Mutation at the end of the last chunk
        #     continue

            
        if opcode == 'replace':
            for i in range(a0, a1):
                if i < len(a) and (b0 + (i - a0)) < len(b):
                    mutations.append(f"{i}_S_{b[b0 + (i - a0)]}{a[i]}")
            #mutations.append(f"{a0}_S_{b[b0:b1]}{a[a0:a1]}")
        elif opcode == 'insert':
            for i in range(b0, b1):
                #if i < len(a) and (b0 + (i - a0)) < len(b):
                mutations.append(f"{i}_D_{b[b0:b1]}")
            #mutations.append(f"{a0}_D_{b[b0:b1]}")
        # elif opcode == 'delete':
        #     for i in range(a0, a1):
        #         #if i < len(a) and (b0 + (i - a0)) < len(b):
        #         mutations.append(f"{i}_D_{a[a0:a1]}")
            #mutations.append(f"{a0}_I_{a[a0:a1]}")
        elif opcode == 'delete':
            for i in range(a0, a1):
                mutations.append(f"{i}_I_{a[i]}")  # Deletion
            # If b is shorter than a, treat the remaining portion of 'a' as deletion
        # if len(b) < len(a):
        #     for i in range(len(b), len(a)):
        #         mutations.append(f"{i}_D_{a[i]}")  # Missing from b (deletion)
    
    return mutations

def analyze_sequences(seq_list, default_motif, max_sequence_length=None):
    """
    Analyzes each sequence in the sequence list, picks the motif orientation from
    the A/T content of the read, and identifies mutations relative to that motif.
    
    seq_list (list): List of tuples (ID, sequence) to be analyzed.
    default_motif (str): Default motif to use if C and G counts are equal.
    
    return list of rows with sequence analysis results (for TSV output).
    """
    all_rows = []
    trans_table = str.maketrans('ACGT', 'TGCA')
    count_A_motif = default_motif.count("A")
    count_T_motif = default_motif.count("T")

    # determine motif 
    if count_A_motif > count_T_motif: # initial motif is A
        motif_A=default_motif
        motif_T=default_motif.translate(trans_table)[::-1]
    if count_A_motif < count_T_motif: # initial motif is T
        motif_T=default_motif
        motif_A=default_motif.translate(trans_table)[::-1]
    if verbose:
        print("motif_T", motif_T)
        print("motif_A",motif_A)

    # One decomposer for the whole run (it used to be rebuilt for every read)
    tr_decomposer = Decomposer()
    # TRAP libraries are dominated by identical reads; analyse each distinct
    # sequence once and reuse the result.
    cache = {}

    for seq_id, seq in seq_list:
        # Only analyze sequences that are at most max_sequence_length bp
        if max_sequence_length is not None and len(seq) > max_sequence_length:
            continue  # Skip sequences larger than 96 or any value of max seq len. bp
        seq_to_analyze = seq
        if verbose:
            print(f"\nWorking on: {seq_id}")

        cached = cache.get(seq)
        if cached is not None:
            row = dict(cached)
            row["Sequence_ID"] = seq_id
            all_rows.append(row)
            continue

        # TRviz raises ValueError on any base other than A/C/G/T (e.g. N), which
        # used to abort the whole sample before any output was written. Keep the
        # read in the table as unclassified (Class = NA) instead.
        if set(seq_to_analyze.upper()) - set("ACGT"):
            invalid_reads.add(seq_id)
            all_rows.append({
                "Sequence_ID": seq_id,
                "Sequence": seq,
                "Analyzed_Region": seq_to_analyze,
                "Pattern_check": "NA",
                "Chunks": "",
                "Filtered_chunks": "",
                "Num_chunks_filtered": 0,
                "Num_chunks_raw": 0,
                "Mutations_count": 0,
                "Mutation_details": "",
                "problematic_ones": ""
            })
            continue

        # Determine strand from the A and T counts of the read
        count_A = seq_to_analyze.count("A")
        count_T = seq_to_analyze.count("T")

        # determine what motif to use in the sequence
        if count_A > count_T:
            motif = motif_A
        elif count_T > count_A:
            motif = motif_T
        else:
            motif = motif_A

        # if default_motif == 6:  # 6bp
        #     if count_A > count_T:
        #         motif = "AACCGA"
        #     elif count_T > count_A:
        #         motif = "TCGGTT"
        #     else:
        #         motif = "AACCGA"  # If equal CG, use the user-provided motif
        
        # if default_motif == 7:  # 7bp
        #     if count_A > count_T:
        #         motif = "AACCCGA"
        #     elif count_T > count_A:
        #         motif = "TCGGGTT"
        #     else:
        #         motif = "AACCCGA"

        # if default_motif != 6 and default_motif != 7:
        #     print("not support k-mer at this point")
        #     print("running with 6-mer (AACCGA)")
        #     if count_A > count_T:
        #         motif = "AACCGA"
        #     elif count_T > count_A:
        #         motif = "TCGGTT"
        #     else:
        #         motif = "AACCGA"
        
        if verbose:
            print(f"Motif chosen for this sequence: {motif} (A={count_A}, T={count_T})")

        # cut the whole read into chunks
        chunks = tr_decomposer.decompose(seq_to_analyze, motif)

        if verbose:
            print("chunks",chunks)

        num_chunks = len(chunks)
        all_chunks = []
        all_mutation_details = []
        filtered_chunk=[]
        problematic=[]

        for i, chunk in enumerate(chunks):
            # pilot: Check if the first or last chunk is too short (less than 3 bp)
            # if (i == 0 and len(chunk) < 3) or (i == num_chunks - 1 and len(chunk) < 3):
            #     continue  # Skip the first and last chunks if they're shorter than 3 bp
            
            # get mutation info
            mutations = classify_mutation(chunk, motif, i, num_chunks)
            # print("chunk", chunk)
            # print("mutation",mutations)
            # print("len mutations", len(mutations))

            #mutation_details = ",".join(mutations) if mutations else "None"
            if not mutations:
                mutation_details = "None"                    # no mutations found
            elif len(mutations) <= allowed_mutations:
                mutation_details = ",".join(mutations)       # keep valid mutations
            else:
                mutation_details = "Filtered"             # too many errors (more than allowed)


            all_chunks.append(chunk)
            all_mutation_details.append(mutation_details)

            # print("mutation_details",mutation_details)
            
            # high quality chunks need to have: longer than min chunk len, shorter than max chunk len
            # number of mutations must be fewer than or equal to allowed_mutations
            if len(chunk) > min_chunk_len and len(chunk) < max_chunk_len and len(mutations) <= allowed_mutations or mutation_details == "None":
                filtered_chunk.append(chunk)
            else:
                problematic.append(chunk)
        
        filtered_mut_details = []
        filtered_mut_count = 0
        for i, chunk in enumerate(all_chunks):
            if chunk in filtered_chunk:
                # print(all_chunks)
                # print(filtered_chunk)
                md = all_mutation_details[i]
                #filtered_mut_details.append(md)
                if md != "Filtered":
                    filtered_mut_details.append(md)
                    if md!="None":
                        filtered_mut_count += len(md.split(","))


        # prepare writing out
        row = {
            "Sequence_ID": seq_id,
            "Sequence": seq,
            "Analyzed_Region": seq_to_analyze,  # Add the region actually analyzed
            "Pattern_check": motif,  
            "Chunks": ",".join(all_chunks),
            "Filtered_chunks": ",".join(filtered_chunk),
            "Num_chunks_filtered": len(filtered_chunk),  # Count of chunks after excluding short ones (after filtered)
            "Num_chunks_raw": len(all_chunks),  # Number of raw chunks before filtering
            # "Mutations_count": sum(len(m.split(',')) for m in all_mutation_details if m != "None"),
            # "Mutation_details": ";".join(all_mutation_details),
            "Mutations_count": filtered_mut_count,          # filtered chunks only
            "Mutation_details": ";".join(filtered_mut_details),  # filtered chunks only
            "problematic_ones": ";".join(problematic) # problematic one
        }

        cache[seq] = row
        all_rows.append(row)

    return all_rows


def write_merged_results(output_file, all_results, include_chunks=True):
    """
    Merges results from multiple motifs and writes to a single TSV file.
    Each motif gets its own set of columns with mutation count and filtering info on one line.
    
    inputs:
        output_file (str): Path to the output TSV file.
        all_results (list): List of tuples (motif, rows) for each motif analyzed.
        include_chunks (bool): Whether to include Chunks and Filtered_chunks columns in output.

    """
    merged_rows = []
    
    # Every motif pass walks the same reads in the same order, so row i of each
    # pass is the same read. Indexing by position replaces the former
    # next(...) scans, which were O(n^2) in the number of reads and also picked
    # the wrong row if two reads shared an ID.
    for idx, first_row in enumerate(all_results[0][1]):
        seq_id = first_row["Sequence_ID"]
        merged_row = {"Sequence_ID": seq_id}

        # Get the sequence
        merged_row["Sequence"] = first_row["Sequence"]

        # fraction of the read covered by chunks that pass the filters, per motif
        read_length = len(merged_row["Sequence"])
        explained_frac = {}

        # Add columns for each motif (chunks, filtering info, and mutation count)
        for motif_input, rows in all_results:
            row = rows[idx]
            if row["Sequence_ID"] != seq_id:
                raise RuntimeError(f"Row order mismatch between motif passes at read {idx}: "
                                   f"{seq_id} vs {row['Sequence_ID']}")

            # columns for either 6 or 7bp (using suffix format)
            motif_suffix = f"_{len(motif_input)}bp"
            if include_chunks:
                merged_row[f"Chunks{motif_suffix}"] = row["Chunks"]
                merged_row[f"Filtered_chunks{motif_suffix}"] = row["Filtered_chunks"]
                # include problematic chunks in full output
                merged_row[f"problematic_ones{motif_suffix}"] = row.get("problematic_ones", "")
            merged_row[f"Num_chunks_raw{motif_suffix}"] = row["Num_chunks_raw"]
            merged_row[f"Num_chunks_filtered{motif_suffix}"] = row["Num_chunks_filtered"]
            merged_row[f"Mutations_count{motif_suffix}"] = row["Mutations_count"]
            merged_row[f"Mutation_details{motif_suffix}"] = row["Mutation_details"]
            filtered_bases = sum(len(c) for c in row["Filtered_chunks"].split(",") if c)
            explained_frac[motif_suffix] = filtered_bases / read_length if read_length else 0.0
        
        # compare the first and the second motif (6 and 7 bp by default) based on
        # average mutations per filtered chunk. The variables keep their _6bp/_7bp
        # names; with --motifs they stand for the first and the second motif, and
        # with a single motif the second one simply has no chunks.
        suffix_1 = f"_{len(all_results[0][0])}bp"
        suffix_2 = f"_{len(all_results[1][0])}bp" if len(all_results) > 1 else None
        chunks_6bp = merged_row.get(f"Num_chunks_filtered{suffix_1}", 0)
        chunks_7bp = merged_row.get(f"Num_chunks_filtered{suffix_2}", 0) if suffix_2 else 0

        # Optional evidence thresholds. A motif that does not reach them is treated
        # as having no usable chunks. With the defaults (1 and 0.0) nothing changes.
        if chunks_6bp < min_repeats or explained_frac.get(suffix_1, 0.0) < min_explained_frac:
            chunks_6bp = 0
        if chunks_7bp < min_repeats or explained_frac.get(suffix_2, 0.0) < min_explained_frac:
            chunks_7bp = 0
        mutations_6bp = merged_row.get(f"Mutations_count{suffix_1}", float('inf'))
        mutations_7bp = merged_row.get(f"Mutations_count{suffix_2}", float('inf'))

        # Calculate average mutations per filtered chunk (avoid divide by zero)
        avg_mut_6bp = mutations_6bp / chunks_6bp if chunks_6bp else float('inf')
        avg_mut_7bp = mutations_7bp / chunks_7bp if chunks_7bp else float('inf')

        # If both have no filtered chunks, cannot analyze - say NA
        if chunks_6bp == 0 and chunks_7bp == 0:
            best_motif = "NA"
        # If one has no filtered chunks, the other is better 
        elif chunks_6bp == 0:
            best_motif = "TR2"
        elif chunks_7bp == 0:
            best_motif = "TR1"
        # If both have filtered chunks, compare by average mutation per filtered chunk (lower is better)
        else:
            if avg_mut_6bp < avg_mut_7bp:
                best_motif = "TR1" # 6bp is better
            elif avg_mut_7bp < avg_mut_6bp:
                best_motif = "TR2"
            else:
                best_motif = "same"
        
        merged_row["Class"] = best_motif # merge that in

        if qc_columns:
            merged_row["Read_length"] = read_length
            for motif_input, _ in all_results:
                motif_suffix = f"_{len(motif_input)}bp"
                merged_row[f"Explained_frac{motif_suffix}"] = f"{explained_frac[motif_suffix]:.3f}"
        
        merged_rows.append(merged_row)
    
    # prep to write out
    fieldnames = ["Sequence_ID", "Sequence"]
    for motif_input, _ in all_results:
        motif_suffix = f"_{len(motif_input)}bp"
        if include_chunks:
            fieldnames.extend([
                f"Chunks{motif_suffix}",
                f"Filtered_chunks{motif_suffix}",
                f"problematic_ones{motif_suffix}"
            ])
        fieldnames.extend([
            f"Num_chunks_raw{motif_suffix}",
            f"Num_chunks_filtered{motif_suffix}",
            f"Mutations_count{motif_suffix}",
            f"Mutation_details{motif_suffix}"
        ])
    fieldnames.append("Class") 
    if qc_columns:
        fieldnames.append("Read_length")
        for motif_input, _ in all_results:
            fieldnames.append(f"Explained_frac_{len(motif_input)}bp")
    
    # Write data to TSV file
    with open(output_file, mode="w", newline="") as file:
        # lineterminator="\n": the csv module writes Windows line endings (\r\n) by
        # default, which leaves an invisible \r on the Class column for awk/grep/cut
        writer = csv.DictWriter(file, fieldnames=fieldnames, delimiter='\t', lineterminator="\n")
        writer.writeheader() 
        writer.writerows(merged_rows) 

    # number of reads in each class, for the per-sample summary
    class_counts = {"TR1": 0, "TR2": 0, "same": 0, "NA": 0}
    for merged_row in merged_rows:
        class_counts[merged_row["Class"]] += 1
    return class_counts



# Parse the sequences from the fastq.gz file
# but should i add parsing from fastq tho
# seq_list = parse_fastq_gz(fastq_gz_file)
seq_list=parse_fastq(fastq_gz_file)

# seq_list = ["CCGGTTTCGGGTTCGTTTTTGGGTTTCGTTTTTC", "TCGGTTCCGGTTCGGTTTCGGGTTTTCGGTTTCGTGTTT"]

# run analysis for each motif
all_results = []
for motif_input in default_motifs:
    print(f"Analyzing motif: {motif_input}", file=sys.stderr)
    rows = analyze_sequences(seq_list, motif_input, max_sequence_length)
    all_results.append((motif_input, rows))

# Merge results 
class_counts = write_merged_results(f"{output_header}_results.tsv", all_results, True)

# One-line summary per sample, so the read-count table can be built without
# re-reading the full results file.
n_total = len(seq_list)
n_too_long = sum(1 for _, seq in seq_list if max_sequence_length is not None and len(seq) > max_sequence_length)
summary_fields = ["Sample", "total_reads", "too_long", "analyzed", "non_ACGT",
                  "TR1_reads", "TR2_reads", "same_reads", "NA_reads"]
summary_values = [output_header.split("/")[-1], n_total, n_too_long, n_total - n_too_long, len(invalid_reads),
                  class_counts["TR1"], class_counts["TR2"], class_counts["same"], class_counts["NA"]]
with open(f"{output_header}_summary.tsv", "w") as fh:
    fh.write("\t".join(summary_fields) + "\n")
    fh.write("\t".join(str(v) for v in summary_values) + "\n")
print(", ".join(f"{k}={v}" for k, v in zip(summary_fields, summary_values)), file=sys.stderr)
if invalid_reads:
    print(f"WARNING: {len(invalid_reads)} read(s) contain non-ACGT bases and were left unclassified (Class = NA)",
          file=sys.stderr)
print("done, have a nice day")
