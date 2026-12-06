# TRAP sequencing analysis scripts

Scripts for the TRAPNGS analysis in Samo, Nguyen, Kumawat and Choi, "Rapid evolution and functional divergence of the telomerase in monkeyflowers (Mimulus) with a duplicated telomerase RNA", Genetics (doi: 10.1093/genetics/iyag337).

## Requirements

| Tool | Version used for the paper |
| --- | --- |
| BBTools (`bbduk.sh`) | not recorded; add the version you ran |
| BWA-MEM2 | 2.2.1 |
| SAMtools | 1.21 |
| Python | 3.12.0 |
| TRviz | 1.2.0 |

Python packages are listed in `requirements.txt` (`pip install -r requirements.txt`).

**Use TRviz 1.2.0 to reproduce the paper.** Newer TRviz releases break ties in the decomposition differently. On simulated reads, TRviz 1.4.2 changed the TR1/TR2 call of about 2% of reads relative to 1.2.0.

The input and output directories are set at the top of each shell script and need to be edited for your system.

## Steps

### 1. Adapter and primer trimming was performed using the script
01trimming_primeradopter.sh

Removes the TS21 primer and the HisPR primer from both ends of each read with four `bbduk.sh` passes. R1 and R2 are trimmed as separate single-end files. Everything after the 3' primer, including the Illumina adapter, is removed with it.

### 2. The trimmed sequencing reads were then aligned against the Escherichia coli K-12 MG1655 reference genome using BWA-MEM2 as scripted in
02align_ecoli_single_end.sh

Index the reference first with `bwa-mem2 index`.

### 3. The mean sequencing coverage of the E. coli spike-in reference genome was calculated for each BAM file using script
03ecoli_coverage.sh

Writes `ecoli_coverage/ecoli_coverage.tsv` (mean depth over all positions of the reference).

### 4. Reads that did not align to the E. coli reference genome were subsequently extracted in FASTQ format using
04extract_non_ecoli_reads.sh

### 5. TRAP product decomposition and counting were performed on the extracted reads using the custom Python script
05run_main_py.sh

This runs `main_2.py` (in this repository) on every FASTQ file. Under `sbatch`, set `PYTHON_SCRIPT=/path/to/main_2.py`, because Slurm runs a spool copy of the shell script.

### shell script for running Mver and Mlew data
run_main_py_VER.sh and run_TRAP_LEW.sh

The same as step 5, restricted to the `ver_*` and `lew_*` files.

### 5b. Read-count table
05b_make_read_counts.py

Collects the TR1 and TR2 read counts and the E. coli coverage into `TRAP_read_counts.tsv`, the input of step 6. See the notes at the top of the script for what it assumes.

```
python3 05b_make_read_counts.py --results_dir TRAP_reads_results \
    --coverage ecoli_coverage/ecoli_coverage.tsv --out TRAP_read_counts.tsv
```

### 6. The normalization of TRAP product counts to E. coli genome coverage, statistic analysis, and visualization of data was performed using
06_normalized_Plots_TRAP_products.py

```
python3 06_normalized_Plots_TRAP_products.py TRAP_read_counts.tsv --outdir plots
```

Writes the normalized table, four PDF bar plots, and `TRAP_mannwhitney_tests.tsv` with the two-sided Mann-Whitney U test behind every bracket on the plots (unadjusted p-value, and a Holm-adjusted p-value for the three species comparisons of each measure).

## What main_2.py does

```
python3 main_2.py reads.fastq.gz --output_name sample
```

For every read of at most `--max_seq_length` bases (default 96; longer reads are not TRAP products that were trimmed at both ends):

1. The strand is taken from the A and T counts of the read. A-rich reads are compared with `AACCGA` and `AACCCGA`, T-rich reads with `TCGGTT` and `TCGGGTT`. These are the TTTCGG (TR1, 6 bp) and TTTCGGG (TR2, 7 bp) repeats, written in the phase in which they follow the TS21 primer.
2. TRviz cuts the read into chunks twice, once with the 6 bp motif and once with the 7 bp motif.
3. Each chunk is compared with the motif (`difflib.SequenceMatcher`). A chunk is kept if it is longer than `--min_chunk_len` (default 4), shorter than `--max_chunk_len` (default 10), and has at most `--max_mutation` differences (default 2).
4. The read is assigned to the motif with the lower number of differences per kept chunk: `TR1` (6 bp), `TR2` (7 bp), `same` (tie), or `NA` (no chunk kept for either motif, or the read has a base other than A/C/G/T).

Output:

* `sample_results.tsv`: one row per read with the chunks, kept chunks, differences and `Class`.
* `sample_summary.tsv`: one row with the number of reads in each class.

Options that are off by default, so that the default output is the published analysis:

| Option | Effect |
| --- | --- |
| `--distance edit` | count differences as the true minimum edit distance instead of the `difflib` comparison |
| `--min_repeats N` | require at least N kept chunks before a read is assigned |
| `--min_explained_frac F` | require the kept chunks to cover at least a fraction F of the read |
| `--qc_columns` | add `Read_length`, `Explained_frac_6bp` and `Explained_frac_7bp` to the results table |
| `--verbose` | print the decomposition of every read |
