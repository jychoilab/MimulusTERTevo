# TRAPNGS: counting telomerase products from sequenced TRAP reactions

These scripts take paired-end Illumina reads from a telomeric repeat amplification protocol (TRAP) reaction and tell you how many telomerase products each library contains, how many repeats each product has, and, when telomerase makes two kinds of repeat, how many products of each kind there are. With a DNA spike-in, counts are normalized so that libraries can be compared.

What you supply: the reads, your two TRAP primers, and the repeat unit (or two) your telomerase makes. A spike-in genome is optional.

The scripts were written for Samo, Nguyen, Kumawat and Choi, "Rapid evolution and functional divergence of the telomerase in monkeyflowers (Mimulus) with a duplicated telomerase RNA", Genetics (doi: 10.1093/genetics/iyag337). The primers and repeats of that study are the defaults; see [Settings of the Mimulus study](#settings-of-the-mimulus-study).

## The short version

```
# 1. install (once)
pip install -r requirements.txt

# 2. check the installation on the example reads (takes a second)
python3 main_2.py example/example_reads.fastq --output_name example/my_run
diff example/my_run_results.tsv example/expected_results.tsv      # no output = correct

# 3. run everything on your reads
bash run_trap_pipeline.sh -i raw_fastq -o trap_out \
    -f FORWARD_PRIMER -R REVERSE_PRIMER -m "REPEAT_UNIT"

# 4. the answer is in
cat trap_out/TRAP_read_counts.tsv
```

## Contents

1. [Install](#1-install)
2. [Check the installation](#2-check-the-installation)
3. [What to know about your assay](#3-what-to-know-about-your-assay)
4. [Prepare your reads](#4-prepare-your-reads)
5. [Run the pipeline](#5-run-the-pipeline)
6. [Compare groups of libraries](#6-compare-groups-of-libraries)
7. [Reading the output](#7-reading-the-output)
8. [How it works](#8-how-it-works)
9. [All options](#9-all-options)
10. [Running on a Slurm cluster](#10-running-on-a-slurm-cluster)
11. [Settings of the Mimulus study](#settings-of-the-mimulus-study)
12. [Versions](#versions)
13. [Error messages](#error-messages)

## 1. Install

| Tool | Needed for | Version used in the Mimulus study |
| --- | --- | --- |
| Python 3 with the packages in `requirements.txt` | everything | Python 3.12.0, TRviz 1.2.0 |
| BBTools (`bbduk.sh`) | spike-in normalization only | not recorded |
| BWA-MEM2 | spike-in normalization only | 2.2.1 |
| SAMtools | spike-in normalization only | 1.21 |

With conda:

```
conda create -n trap -c conda-forge -c bioconda python=3.12 bbmap bwa-mem2 samtools
conda activate trap
pip install -r requirements.txt
```

TRviz is pinned to 1.2.0 in `requirements.txt`. Newer TRviz releases break ties differently when they cut a read into repeat units, which changed the class of 2 to 3% of reads in tests.

## 2. Check the installation

**The classifier.** `example/example_reads.fastq` holds ten short products that cover every outcome (they use the default repeats, TTTCGG and TTTCGGG):

```
python3 main_2.py example/example_reads.fastq --output_name example/my_run
```

```
Sample=my_run, total_reads=10, too_long=1, analyzed=9, non_ACGT=1, TR1_reads=4, TR2_reads=3, same_reads=1, NA_reads=1
WARNING: 1 read(s) contain non-ACGT bases and were left unclassified (Class = NA)
```

```
diff example/my_run_results.tsv example/expected_results.tsv
```

No output from `diff` means your installation gives the expected result.

| Read | Sequence | Class | Why |
| --- | --- | --- | --- |
| `tr1_five_repeats` | `TCGGTT` x 5 | TR1 | perfect repeats of the first motif |
| `tr2_five_repeats` | `TCGGGTT` x 5 | TR2 | perfect repeats of the second motif |
| `tr1_other_strand` | `AACCGA` x 5 | TR1 | the same product read from the other end |
| `tr2_other_strand` | `AACCCGA` x 4 | TR2 | as above, second motif |
| `tr1_one_substitution` | one unit is `TCGATT` | TR1 | 1 difference from the first motif, 5 from the second |
| `tr2_one_missing_base` | one unit is `TCGGGT` | TR2 | 1 difference from the second motif, 6 from the first |
| `tr1_tr2_alternating` | `TCGGTT TCGGGTT` x 2 | same | 2 differences either way, a tie |
| `contains_N` | has an `N` | NA | cannot be cut into repeat units |
| `not_a_repeat` | 42 bp of unrelated sequence | TR1 | one stretch of six bases happens to resemble the motif; this is why the pipeline first requires both primers |
| `too_long_100bp` | 100 bp | (not in the table) | longer than `--max_seq_length` |

**The product extractor.** `example/example_raw_reads.fastq` has seven untrimmed 151 bp reads (default primers):

```
python3 01b_extract_products.py example/example_raw_reads.fastq --out example/my_products.fastq
diff example/my_products.fastq example/expected_products.fastq
```

```
5 of 7 reads have both primers (3 from the forward-primer side, 2 from the reverse-primer side); 1 have nothing between the primers; 4 products written
```

| Read | Outcome |
| --- | --- |
| `forward_side_full_primers` | product kept |
| `reverse_side_full_primers` | product kept |
| `forward_side_short_reverse_primer` | product kept; only 23 bases of the reverse primer before the adapter |
| `reverse_side_short_reverse_primer` | product kept; the read starts 9 bases into the reverse primer |
| `one_primer_only` | dropped: an unrelated fragment followed by one primer |
| `no_primer` | dropped |
| `primer_dimer` | dropped: nothing between the two primers |

## 3. What to know about your assay

| You need | Option | Default (Mimulus study) | Notes |
| --- | --- | --- | --- |
| Forward (substrate) primer, 5' to 3' | `-f` | TS21, `GACAATCCGTCGAGCAGAGTT` | the primer telomerase extends |
| Reverse primer, 5' to 3' | `-R` | HisPR, `CCGAATTCAAACCTGAAACCTGAAACCTGAAACC` | as ordered, not reverse-complemented |
| Repeat unit, or two | `-m` | `"AACCGA AACCCGA"` | either strand, any rotation; see below |
| Spike-in genome (optional) | `-r` | none | FASTA of the DNA you added, for example *E. coli* K-12 MG1655 (NCBI NC_000913.3) |

**Repeat units.** Give one unit if your telomerase makes one kind of repeat, for example `-m "TTTAGGG"` for the common plant repeat or `-m "TTAGGG"` for the vertebrate one. Give two if you want products sorted into two kinds; the two must differ in length. Products closer to the first unit are called `TR1` and products closer to the second `TR2` (the names come from the two telomerase RNAs of *Mimulus lewisii*; read them as "first motif" and "second motif"). With one unit, every product is `TR1` or `NA`.

A unit can be written from either strand and starting at any base: `TTTAGGG`, `AGGGTTT` and `CCCTAAA` all describe the same repeat. The one requirement is that it has more A than T or more T than A, because that is how the strand of each read is recognized.

## 4. Prepare your reads

* Paired-end Illumina reads, **one `fastq.gz` file per mate**, all in one folder. R1 and R2 are processed as separate files.
* File names must contain `_R1` or `_R2` (for example `sampleA_S5_L001_R1_001.fastq.gz`), so that the two mates of a library can be added up.
* Reads must be untrimmed: the primers are how products are recognized.
* For group comparisons (section 6), put a tag for the group in each name, for example `wildtype_rep1_R1.fastq.gz` and `mutant_rep1_R1.fastq.gz`.

A run downloaded from SRA as one file has R1 and R2 interleaved (read 1, its mate, read 2, its mate, ...). Split it first:

```
acc=SRR00000000
zcat ${acc}.fastq.gz | awk -v a=${acc}_R1_001.fastq -v b=${acc}_R2_001.fastq \
    '{ if (int((NR-1)/4) % 2 == 0) print > a; else print > b }'
gzip ${acc}_R1_001.fastq ${acc}_R2_001.fastq
```

## 5. Run the pipeline

Products only, no spike-in:

```
bash run_trap_pipeline.sh -i raw_fastq -o trap_out \
    -f AATCCGTCGAGCAGAGTT -R GCGCGGCTTACCCTTACCCTTACCCTAACC -m "TTAGGG"
```

With a spike-in, to get normalized counts:

```
bash run_trap_pipeline.sh -i raw_fastq -o trap_out -r reference/spikein.fa \
    -f AATCCGTCGAGCAGAGTT -R GCGCGGCTTACCCTTACCCTTACCCTAACC -m "TTAGGG"
```

With the default primers and repeats, `-f`, `-R` and `-m` can be left out.

| Option | Meaning |
| --- | --- |
| `-i` | folder with the raw `*.fastq.gz` files |
| `-o` | output folder (created if missing) |
| `-r` | spike-in reference FASTA (optional; indexed the first time) |
| `-f`, `-R` | forward and reverse primer |
| `-m` | one or two repeat units, in quotes |
| `-l` | longest product to analyse, in bases (default 96) |
| `-t` | threads for alignment and sorting (default 8) |

What it prints, for a library with a spike-in (both mates):

```
Libraries found: 2 files in raw_fastq
==========================================
sampleA_R1_001
  spike-in mean depth: 1.73935
  6760 of 349561 reads have both primers (3526 from the forward-primer side, 3234 from the reverse-primer side); 4 have nothing between the primers; 6756 products written
  total_reads=6756, too_long=15, analyzed=6741, non_ACGT=0, TR1_reads=2429, TR2_reads=149, same_reads=98, NA_reads=4065
==========================================
sampleA_R2_001
  spike-in mean depth: 1.73336
  8200 of 349561 reads have both primers (6580 from the forward-primer side, 1620 from the reverse-primer side); 4 have nothing between the primers; 8196 products written
  total_reads=8196, too_long=9, analyzed=8187, non_ACGT=0, TR1_reads=2484, TR2_reads=147, same_reads=89, NA_reads=5467
==========================================
Done. Read counts per library:
Sample   TR1_reads  TR2_reads  Combined_E_coli_coverage  same_reads  NA_reads  Mates
sampleA  4913       296        3.47271                   187         9532      R1+R2
```

A library of 350,000 read pairs with few products takes about a minute; one with several hundred thousand products takes several minutes.

What is in the output folder:

| Path | Contents |
| --- | --- |
| `TRAP_read_counts.tsv` | **the main result**: product counts (and spike-in coverage) per library |
| `TRAP_reads_results/*_results.tsv` | every product with its repeat units and class |
| `TRAP_reads_results/*_summary.tsv` | products per class, one row per file |
| `products/*_products.fastq.gz` | the products (what lay between the two primers) |
| `products/*_extract_stats.tsv` | how many reads had both primers |
| `logs/` | the log of each tool, per file |
| `ecoli_coverage/ecoli_coverage.tsv`, `bam_single/`, `trimmed_files/` | with a spike-in only: mean depth per file, and the alignments and trimmed reads behind it |

## 6. Compare groups of libraries

With a spike-in, `06_normalized_Plots_TRAP_products.py` normalizes the counts, tests every pair of groups, and draws bar plots. Tell it which tags in the sample names mark the groups:

```
python3 06_normalized_Plots_TRAP_products.py trap_out/TRAP_read_counts.tsv \
    --groups wildtype,mutant --labels "Wild type,Mutant" --outdir trap_out/plots
```

Each sample name must contain one of the tags. Any number of groups from two up works; they are plotted in the order given.

Normalized value = product reads / spike-in coverage, that is, products per 1x coverage of the spike-in genome. For the library above: (4913 + 296) / 3.47271 = 1,500.

| Output file | Contents |
| --- | --- |
| `TRAP_normalized_input.tsv` | the count table plus the normalized `TR1`, `TR2` and `TR1_plus_TR2` columns |
| `TR1_plus_TR2_bar_log10_clean.pdf`, `..._stars.pdf` | all products per group, without and with significance brackets |
| `TR1_vs_TR2_bar_log10_clean.pdf`, `..._stars.pdf` | the two kinds of product side by side per group (only when two repeat units were used) |
| `TRAP_mannwhitney_tests.tsv` | every test behind the brackets |

Bars are the mean of the log10 values, error bars one standard deviation, points the individual libraries. Tests are two-sided Mann-Whitney U tests between groups. The test table looks like this (made-up numbers):

```
Measure       Group1    Group2  n1  n2  U     p_value  Stars  p_holm
TR1_plus_TR2  wildtype  mutant  4   4   16.0  0.0286   *      0.0286
```

`Stars` uses the unadjusted `p_value` (`*` < 0.05, `**` < 0.01, `***` < 0.001, `****` < 0.0001). `p_holm` is adjusted for the number of group pairs. Keep the group size in mind: with three libraries per group the smallest possible two-sided p-value is 0.1, and with four it is 0.029.

## 7. Reading the output

**The count table** (`TRAP_read_counts.tsv`):

| Column | Meaning |
| --- | --- |
| `Sample` | library (file name up to `_R1` / `_R2`) |
| `TR1_reads`, `TR2_reads` | products of the first and of the second repeat unit, R1 and R2 added |
| `Combined_E_coli_coverage` | mean spike-in depth, R1 and R2 added; `NA` without a spike-in |
| `same_reads`, `NA_reads` | products that tied between the two units, and reads that could not be called; not counted as products |
| `Mates` | which mates were added |

Because the two mates of a pair read the same product from opposite ends, each product is counted twice when both mates are added. The spike-in coverage is added over both mates as well, so normalized values are not affected.

**The classes:**

| Class | Meaning |
| --- | --- |
| `TR1` | made of the first repeat unit (or closer to it than to the second) |
| `TR2` | closer to the second repeat unit |
| `same` | equally close to both |
| `NA` | no recognizable repeat unit, or a base other than A/C/G/T. Primer dimers, with only a few bases between the primers, end up here |

**The results table** (`*_results.tsv`) has one row per product. The seven middle columns are given per repeat unit, with the unit's length as a suffix (`_6bp` and `_7bp` for the default units).

| Column | Contents |
| --- | --- |
| `Sequence_ID` | read name |
| `Sequence` | the product |
| `Chunks` | the repeat units the product was cut into, comma separated |
| `Filtered_chunks` | the units that passed the filter |
| `problematic_ones` | the units that did not, semicolon separated |
| `Num_chunks_raw` | number of units |
| `Num_chunks_filtered` | number of kept units, that is, the number of repeats in the product |
| `Mutations_count` | differences from the perfect unit, summed over kept units |
| `Mutation_details` | the differences of each kept unit, semicolon separated |
| `Class` | `TR1`, `TR2`, `same` or `NA` |

How to read `Mutation_details`:

| Entry | Meaning |
| --- | --- |
| `None` | the unit is perfect |
| `3_S_GA` | substitution at position 3 (counted from 0): the motif has G, the read has A |
| `4_D_G` | the read lacks the motif base G at position 4 |
| `4_I_G` | the read has an extra G at position 4 |

**The product reads** (`*_products.fastq.gz`) are named with what was found, for example `@read107 side=forward primer5=21 primer3=26`: which primer the read started with, and how many bases of each primer were present.

Two quick summaries from a results table:

```
cut -f17 sample_results.tsv | sort | uniq -c            # products per class (column 10 with one repeat unit)
awk -F'\t' '$17=="TR1"{print $7}' sample_results.tsv | sort -n | uniq -c    # repeats per TR1 product
```

## 8. How it works

A sequenced TRAP product looks like one of these. Libraries are usually not directional, so R1 and R2 each contain both kinds, and the two mates of a pair read the same product from opposite ends.

```
forward primer | product (repeats)                     | reverse primer, reverse complement | adapter
reverse primer | product (repeats), reverse complement | forward primer, reverse complement | adapter
```

`run_trap_pipeline.sh` does this for each file:

| | What | With | By hand |
| --- | --- | --- | --- |
| A | Spike-in coverage (only with `-r`): trim primers, align to the spike-in genome, mean depth | `bbduk.sh`, `bwa-mem2`, `samtools` | |
| B1 | Keep reads with both primers and write out what lies between them | `01b_extract_products.py` | `python3 01b_extract_products.py reads.fastq.gz --out products.fastq.gz --forward_primer SEQ --reverse_primer SEQ` |
| B2 | Cut each product into repeat units and classify it | `main_2.py` | `python3 main_2.py products.fastq.gz --output_name sample --motifs UNIT [UNIT]` |
| C | One table for all libraries | `05b_make_read_counts.py` | `python3 05b_make_read_counts.py --results_dir TRAP_reads_results --out TRAP_read_counts.tsv [--coverage ecoli_coverage/ecoli_coverage.tsv]` |

(When running `main_2.py` by hand, put the FASTQ file before `--motifs`.)

**Why both primers are required.** A leftover primer can be ligated to an unrelated fragment during library preparation, and such a read looks like a short product if one primer match is enough. Requiring the forward primer at one end and the reverse primer at the other removes those reads. In tests, the second mate confirmed about 9 in 10 products found this way.

**Shortened primers are accepted.** Primer oligos are often missing bases at their 5' end, so the primer in a read can be shorter than the one you ordered. At the start of a read, the tail of the primer is enough (12 bases by default). After the product, the first part of the reverse-complemented primer is enough if the sequencing adapter, or the end of the read, follows it directly. That condition keeps a primer that resembles the repeat from being found inside the product.

**How a product is classified.** For every product of at most `--max_seq_length` bases:

1. **Strand.** The repeat unit is compared on the strand that matches the read: the A-rich form if the read has more A than T, otherwise the T-rich form.
2. **Units.** TRviz cuts the product into units, once per repeat unit given.
3. **Filter.** A unit is kept if its length is within 1 base below and 2 bases above the motif lengths (5 to 9 bases for the default 6 and 7 bp motifs) and it has at most `--max_mutation` differences from the motif (default 2).
4. **Call.** For each motif: differences in kept units / number of kept units. The motif with the lower value wins; equal values give `same`; no kept unit gives `NA`.

Worked example with the default motifs, read `tr1_one_substitution` (`TCGGTT TCGATT TCGGTT TCGGTT TCGGTT`):

* first motif (6 bp): 5 units kept, 1 difference in total, 1 / 5 = 0.2
* second motif (7 bp): 5 units kept, every unit lacks one base, 5 differences counted, 5 / 5 = 1.0
* 0.2 < 1.0, so the read is `TR1`

## 9. All options

**`run_trap_pipeline.sh`**: see section 5.

**`01b_extract_products.py`**

| Option | Effect |
| --- | --- |
| `--forward_primer SEQ`, `--reverse_primer SEQ` | the two primers, 5' to 3' |
| `--min_primer N` | shortest piece of a primer that counts (default 12) |
| `--max_error F` | mismatches allowed in a primer, as a fraction of its length (default 0.1) |
| `--adapter SEQ` | start of the sequencing adapter (default `AGATCGGAAGAGC`, Illumina TruSeq) |

**`main_2.py`**

| Option | Effect |
| --- | --- |
| `--motifs UNIT [UNIT]` | one or two repeat units |
| `--max_seq_length N` | longest product analysed (default 96) |
| `--max_mutation N` | differences allowed in a kept unit (default 2) |
| `--min_chunk_len N`, `--max_chunk_len N` | a kept unit must be longer than the first and shorter than the second (defaults: shortest motif - 2, longest motif + 3) |
| `--min_repeats N` | call a product only if at least N units are kept (default 1) |
| `--min_explained_frac F` | call a product only if the kept units cover at least a fraction F of it (default 0) |
| `--distance edit` | count differences as the minimum edit distance instead of the default block comparison |
| `--qc_columns` | add `Read_length` and one `Explained_frac` column per motif |
| `--verbose` | print how every read was cut |

For example, to leave out products with fewer than two repeats:

```
python3 main_2.py products.fastq.gz --output_name sample --min_repeats 2
```

**`05b_make_read_counts.py`**: `--mates R1` or `--mates R2` counts one mate only (default: both).

**`06_normalized_Plots_TRAP_products.py`**: `--groups`, `--labels`, `--outdir` (section 6).

## 10. Running on a Slurm cluster

```
sbatch --cpus-per-task=8 --mem=16G --time=06:00:00 \
    --wrap "bash /path/to/scripts/run_trap_pipeline.sh -i raw_fastq -o trap_out -r reference/spikein.fa -t 8"
```

Use `--wrap` as shown, or call the script from inside your own job script. If you submit `run_trap_pipeline.sh` itself with `sbatch`, Slurm runs a copy from its spool directory and the script cannot find the Python files beside it. In that case give the folder:

```
sbatch --export=ALL,SCRIPT_DIR=/path/to/scripts run_trap_pipeline.sh -i raw_fastq -o trap_out
```

## Settings of the Mimulus study

`run_trap_pipeline.sh` with no `-f`, `-R` or `-m` uses the primers (TS21, HisPR) and repeats (TTTCGG for TR1, TTTCGGG for TR2) of the study, and the study's spike-in was *E. coli* K-12 MG1655:

```
bash run_trap_pipeline.sh -i raw_fastq -o trap_out -r reference/ecoli_K12_MG1655.fa
python3 06_normalized_Plots_TRAP_products.py trap_out/TRAP_read_counts.tsv --outdir trap_out/plots
```

The plotting script's default groups are the study's species tags (`car`, `lew`, `ver`). Raw reads are in SRA BioProject PRJNA1049363.

**The analysis as published** used a different way of finding product reads: the numbered scripts below, which shorten a read wherever one primer is found, keep the reads that do not map to *E. coli*, and analyse those of 96 bp or less. They are kept so that the published numbers can be reproduced. Their input and output directories are set in the first lines of each script.

| Step | Command | Output |
| --- | --- | --- |
| 1 | `bash 01trimming_primeradopter.sh` | `trimmed_files/*_trimmed.fastq.gz` |
| 2 | `bash 02align_ecoli_single_end.sh` (after `bwa-mem2 index` on the reference) | `bam_single/*.sorted.bam` |
| 3 | `bash 03ecoli_coverage.sh` | `ecoli_coverage/ecoli_coverage.tsv` |
| 4 | `bash 04extract_non_ecoli_reads.sh` | `non_ecoli_reads/*_unmapped.fastq.gz` |
| 5 | `bash 05run_main_py.sh` (or `run_TRAP_LEW.sh`, `run_main_py_VER.sh` for the `lew_*` and `ver_*` files) | `TRAP_reads_results/*_results.tsv` |
| 5b | `python3 05b_make_read_counts.py --results_dir TRAP_reads_results --coverage ecoli_coverage/ecoli_coverage.tsv --out TRAP_read_counts.tsv` | `TRAP_read_counts.tsv` |
| 6 | `python3 06_normalized_Plots_TRAP_products.py TRAP_read_counts.tsv --outdir plots` | plots and test table |

Under `sbatch`, set `PYTHON_SCRIPT=/path/to/main_2.py` for step 5.

## Versions

| Version | What it is |
| --- | --- |
| v1.0 | The scripts as released with the paper. |
| v1.1 | Fixes to the v1.0 scripts; `run_trap_pipeline.sh`, which counts only reads that carry both primers; options for other primers and repeat units; this guide. |

`git checkout v1.0` gives the scripts exactly as released with the paper. In v1.1, the numbered scripts and `main_2.py` at their default settings give the same counts as v1.0.

## Error messages

| Message | Cause and fix |
| --- | --- |
| `ERROR: ... is not on the PATH` | install the tool or activate the environment (section 1) |
| `ERROR: python3 cannot import trviz and Bio` | `pip install -r requirements.txt` |
| `ERROR: no *.fastq.gz files in ...` | the folder given with `-i` is wrong or empty |
| `ERROR: cannot find ... in ...; set SCRIPT_DIR=` | the script was submitted with `sbatch` directly (section 10) |
| `ERROR: motif ... has as many A as T` | write the repeat unit so that A and T counts differ, or it cannot be used (section 3) |
| `ERROR: two motifs of the same length are not supported` | give two units of different length, or one unit |
| `ERROR: --forward_primer is shorter than --min_primer` | lower `--min_primer`, or check the primer sequence |
| `ERROR: no E. coli coverage for ...` | a file name lacks `_R1` / `_R2`, or a library has results but no coverage line |
| `WARNING: N read(s) contain non-ACGT bases ...` | not an error; those reads are in the table with `Class = NA` |
| `ERROR: cannot tell the group (...) from sample name(s)` | a sample name contains none of the tags given with `--groups` |
| `ERROR: no sample name contains the tag(s)` | a tag given with `--groups` matches no sample |
| `ERROR: TR2 is zero or missing for: ...` | a library has no products of that kind, so log10 is undefined; remove it from the table or decide how to handle zeros |
