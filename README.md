# DUX4 polyadenylation signal editing in MiSeq amplicons

These scripts quantify A-to-G editing at five adenines in and immediately adjacent to the **DUX4 polyadenylation signal (PAS)**. They measure how often each site carries a G, which edits occur together on the same read and what fraction of reads contain at least one edit.

The collection covers paired-end MiSeq read processing, alignment, editing tables and position-specific plots. It does not include the additional specificity analyses or the assembly of final manuscript figures.

These are the original analysis scripts used for the manuscript, with annotations and minor technical corrections. They are not a packaged software tool. Analytical parameters and calculations are unchanged.

## Repository contents

```text
README.md
01_Upstream_Analysis/
  01_qc_raw.sh                         FastQC on raw paired reads
  02_fastp_merge.sh                    fastp merging and quality/length filtering
  03_qc_fastqc_merge.sh                FastQC on merged reads
  04_bwa_mem_align_merged.sh           BWA-MEM alignment, sorting and flagstat
  05_bwa_mem_align_merged_filter.sh    BWA-MEM realignment with length and NM filters
02_Downstream_Analysis/
  06_editing_pattern_ananlysis.sh      runs analyze_editing_patterns_v1.py per group
  07_editing_base_ananlysis.sh         runs analyze_position_specific_editing.py per group
  09_editing_effi_base_reads.sh        runs count_AG_per_read.py per library
  analyze_editing_patterns_v1.py       five-site patterns among complete reads
  analyze_position_specific_editing.py independent per-site frequencies and plots
  count_AG_per_read.py                 read-level and A/G base-level efficiencies
```

The original file names, including the spelling `ananlysis`, are kept so that they match the analysis records.

## Workflow

```text
Paired-end FASTQs
  → 01  Check raw read quality
  → 02  Merge overlapping mates and apply quality and length filters
  → 03  Check merged read quality

Merged FASTQs
  ├─ 04  Align to the DUX4 reference and summarise mapping
  └─ 05  Align again and filter by aligned length and edit distance
           ↓
         Filtered BAMs
           ├─ 06  Five-site patterns and co-occurring edits
           ├─ 07  Independent site frequencies and plots
           └─ 09  Per-library read and base editing efficiencies
```

Steps 04 and 05 both start from merged FASTQs. Steps 06, 07 and 09 independently read the filtered BAMs from step 05. The numbering follows the original analysis. Step 08 was an exploratory comparison and is outside this collection.

## Computational environment

The scripts were written for and run on **Linux on a high-performance computing (HPC) cluster**. They contain no scheduler directives, module commands or environment activation. Make the software below available in your own job script or interactive session, then run each step as shown in the sections that follow.

Steps 01, 02 and 04 run up to four jobs concurrently. Each step 04 job uses four BWA threads alongside samtools sort with four additional worker threads, so request enough cores or memory for your scheduler. The settings `MAX_PARALLEL` and `THREADS` at the top of each script control this. Keep the original values to reproduce the analysis as run.

Other operating systems were not used. On macOS, for example, the default `awk` cannot run step 05 and no `python` command is provided by default.

## Software requirements

| Analysis | Software used in the original analysis |
|---|---|
| Quality control | FastQC 0.12.1 (requires a Java runtime) and MultiQC 1.31 (optional report aggregation) |
| Read merging | fastp 1.0.1 |
| Alignment and filtering | BWA-MEM 0.7.18-r1243-dirty and samtools 1.21 |
| Tables and plots | Python 3.10.14 as reported in the manuscript, with pysam, openpyxl, pandas, NumPy, matplotlib and seaborn |

Also required are Bash, standard GNU/Linux utilities including `find`, `grep` and `xargs` with parallel execution (`-P`), and **GNU awk available as `awk`**. Step 05 uses the three-argument `match()` of GNU awk and stops with an error if `awk` is not GNU awk. The downstream Bash scripts invoke Python 3 as `python`, for example from an activated Conda or module environment. Exact Python package versions and the local changes indicated by the BWA build suffix are unknown.

Each upstream script checks that its required programs are on `PATH` and stops with an error message if one is missing. MultiQC is optional and skipped when absent.

## Input preparation

Choose the starting point that matches your available data. The paths below are relative to a private collection directory, `$work`. Replace `GROUP` with the input folder name and `ID` with the library prefix.

| Start | Required input |
|---|---|
| 01 · Paired reads | `01_raw_data/GROUP/ID_R1_001.fastq.gz` and `01_raw_data/GROUP/ID_R2_001.fastq.gz` |
| 04 · Merged reads | `03_fastp_merge_data/GROUP/ID_merged.fastq.gz` |
| 06 · Editing only | Coordinate-sorted `07_alignment_merged_filter/GROUP/ID.filtered.bam` and matching `.bam.bai` index |

Use regular files and preserve library names because they determine grouping. Avoid whitespace, shell metacharacters and reserved folder names such as `logs`, `stats` and `summary`.

### Reference sequence

The biological FASTA is **not distributed with this repository**. Alignment requires an authorised copy of the 322-base reference with a single contig named `DUX4_PAS_Unedited`. Existing BAMs must use the same reference coordinates. The original FASTA file has the following SHA-256 digest, which also depends on line endings and sequence wrapping.

```text
f6748f272d7b06a471b2c167b5bc087b7aa7aa12e591ba65867058875240fc8f
```

### Working directory

Use a fresh private directory for each collection. From the repository root, edit the paths and run the following in Bash. The scripts resolve relative paths from `$work/scripts`. Linking the Python files there lets the Bash scripts find them while keeping data and results outside the repository.

```bash
umask 077
repo="$PWD"
up="$repo/01_Upstream_Analysis"
down="$repo/02_Downstream_Analysis"
work=/path/to/new_private_collection

mkdir -p "$work/scripts"
cd "$work/scripts" || exit 1
ln -s "$down"/*.py .
export MPLBACKEND=Agg

# For alignment only. Use a fresh copy without pre-existing indexes.
reference=/path/to/authorised_reference.fasta
mkdir -p DUX4_PAS_seq
cp "$reference" DUX4_PAS_seq/DUX4_PAS_Unedited.fasta
```

Place the input files in the layout above. Keep the same Bash session and working directory for the commands below. Inspect each step's logs and expected files before continuing. Rerunning a step overwrites its existing results. The scripts report `FAILED` for a failed file and continue with the remaining files, so check the console output and logs.

## Upstream analysis

### 01 · Assess raw read quality

```bash
bash "$up/01_qc_raw.sh"
```

FastQC analyses each gzipped FASTQ in `01_raw_data/GROUP/` using two threads. Inspect the reports in `02_qc_raw_out/` for base quality, read length and adapter content. The console reports the number of successful and failed files for each group. MultiQC combines reports when available.

### 02 · Merge paired reads

```bash
bash "$up/02_fastp_merge.sh"
```

The script matches R1 and R2 by filename suffix. Check mate completeness first because unmatched pairs are skipped. fastp merges overlapping reads and corrects mismatches in the overlap using these options.

```text
--merge --correction --qualified_quality_phred 20 --unqualified_percent_limit 20
--length_required 250 --length_limit 350 --thread 2
```

The quality threshold is Q20, with at most 20% unqualified bases. The length settings are 250–350 bases. Other trimming behaviour follows fastp defaults. Merged reads, residual mates and logs go to `03_fastp_merge_data/`. JSON and HTML reports go to `04_qc_fastp_merge_out/`. Only merged reads proceed to alignment.

**Technical corrections.** Progress messages now go to standard error so that `xargs` receives only R1, R2 and group entries. An empty queue starts no merge. The fastp report, which fastp writes to standard error, is now captured in `ID_fastp.log`; previously it was printed to the console and the log stayed empty. A failed merge is reported as `FAILED`. The fastp options are unchanged.

### 03 · Assess merged read quality

```bash
bash "$up/03_qc_fastqc_merge.sh"
```

FastQC analyses each `*_merged.fastq.gz` with two threads. Review read lengths, quality profiles and report coverage in `05_qc_fastqc_merge_out/`. Compare missing reports with fastp read counts, especially for empty libraries. MultiQC aggregation is optional.

### 04 · Align merged reads and assess mapping

```bash
bash "$up/04_bwa_mem_align_merged.sh"
```

The script runs `bwa index` if the reference `.bwt` file is absent. It aligns each merged FASTQ with `bwa mem -t 4`, converts SAM with `samtools view -bS`, sorts with `samtools sort -@ 4` and runs `samtools index` and `samtools flagstat`. The sorted BAMs, indexes and mapping statistics are in `06_alignment_merged/GROUP/`.

### 05 · Filter alignments

```bash
bash "$up/05_bwa_mem_align_merged_filter.sh"
```

This step checks the reference index and repeats BWA-MEM with four threads on the same merged FASTQs. It skips unmapped records and records without a CIGAR string. Retained records must meet both criteria.

* **At least 200 aligned columns** summed over CIGAR operations `M`, `=` and `X`.
* **An NM tag from 0 to 20 inclusive.** Substitutions and inserted or deleted bases contribute to NM. Insertions and deletions do not add paired alignment columns. Missing NM fails the filter.

The script sorts and indexes `ID.filtered.bam` and `ID.trashed.bam` under `07_alignment_merged_filter/GROUP/`. The latter contains evaluated records that failed either filter. The input count in `filtering_summary.txt` sums these two partitions. It excludes skipped records and can include secondary or supplementary records, so it can differ from FASTQ depth.

**Technical corrections.** The script now stops at the start if `awk` is not GNU awk, instead of failing on every file. A failure anywhere in the BWA and AWK pipe is reported as `FAILED`. Summary percentages with a zero denominator are written as `NA` instead of causing an awk division error. The filter criteria are unchanged.

## Downstream analysis

### Coordinates and read eligibility

The five targets, in reference order, are **238, 241, 242, 243 and 244** (1-based). The PAS hexamer spans 238–243. Position 244 is the adjacent adenine. The scripts use pysam aligned pairs to map reference positions to read bases. Insertions have no reference position and deletions supply no base.

All three analyses use `*.filtered.bam` files. They exclude unmapped, secondary, supplementary and QC-failed records and require **MAPQ ≥30** for the alignment and **base quality ≥30** for each call. A G at a target counts as an edit. A quality-passing non-A/G call can contribute to a denominator.

A **complete read** has a callable base at all five targets. Let **N** denote the number of complete reads in a library or pool. Steps 06 and 09 require complete reads. Step 07 evaluates each site independently.

### 06 · Measure five-site editing patterns

```bash
bash "$down/06_editing_pattern_ananlysis.sh"
```

[analyze_editing_patterns_v1.py](02_Downstream_Analysis/analyze_editing_patterns_v1.py) records the five bases on each complete read in reference order. It counts patterns and G calls for individual libraries and pooled conditions, then writes TSV and Excel tables to `results/editing_pattern/`. The fetch interval extends through position 245, but only the five targets are scored. When both blast and tube filenames occur, the Bash script adds `--compare` for a pooled console comparison.

### 07 · Estimate editing at each position

```bash
bash "$down/07_editing_base_ananlysis.sh"
```

[analyze_position_specific_editing.py](02_Downstream_Analysis/analyze_position_specific_editing.py) counts callable bases separately at each position. A read missing one target can still contribute at the other sites. The script writes individual and pooled TSVs, an Excel workbook, line plots and, where applicable, a heatmap to `results/editing_single_base/`. Plots are saved as PNG and PDF. Axis and colour-bar labels read `A-to-G`, replacing a character that had become `?` through a file-encoding loss.

Steps 06 and 07 print `Success` or `FAILED` for each group. Console status markers in all scripts now use plain text.

### 09 · Estimate editing per read and per A/G base

```bash
bash "$down/09_editing_effi_base_reads.sh"
```

[count_AG_per_read.py](02_Downstream_Analysis/count_AG_per_read.py) counts A, G and other calls on each complete read. It writes one workbook per library to `results/editing_effi_base_reads_level/`.

**Technical correction.** A library with no eligible reads now produces a workbook instead of stopping during summary printing. The read and distribution sheets contain headers only. The summary retains the region and skipped counts and reports zero analysed reads. Undefined percentages, including Percent A, G and Other, appear as `Unavailable` in the workbook, console and fallback summary TSV. Formulas for defined rates are unchanged.

### Running a single group or library

To run the Python programs directly, replace `GROUP` and `ID` below. The first two commands analyse one group and the third analyses one library.

```bash
group=GROUP
id=ID
bamdir="../07_alignment_merged_filter/$group"
mkdir -p ../selected
python analyze_editing_patterns_v1.py "$bamdir" --output-dir ../selected --excel
python analyze_position_specific_editing.py --input "$bamdir" --output "../selected/${group}_single_base"
python count_AG_per_read.py --bam "$bamdir/$id.filtered.bam" --output "../selected/${group}_${id}_AG_counts.xlsx"
```

## Output tables

### Editing frequencies and denominators

For complete reads, **A** and **G** below denote the total numbers of A and G calls across all five sites. Each formula gives a percentage.

| Measurement | Calculation | Source |
|---|---|---|
| Pattern frequency | 100 × reads with the pattern / N | 06 · `Percentage` |
| Site editing among complete reads | 100 × G calls at the site / N | 06 · `Editing_pct` |
| Overall editing across five sites | 100 × G / (5N) | 06 · console summary and 09 · `Percent G` |
| Independent site editing | 100 × G calls at the site / all callable bases at that site | 07 · `A_to_G_editing_pct` |
| Read-level editing | 100 × complete reads with at least one G / N | 09 · Read-Level Editing Efficiency |
| Base-level editing | 100 × G / (A + G) | 09 · Base-Level Editing Efficiency |

Non-A/G calls contribute to the five-site denominator **5N** but are excluded from **A + G**. The two percentages can therefore differ even for the same complete reads.

### File and worksheet guide

The following paths are relative to `$work/results/` when using the Bash scripts.

| File | Contents |
|---|---|
| `editing_pattern/GROUP_editing_analysis.tsv` and `.xlsx` | The TSV has separate sections for site counts and patterns. The workbook includes pooled summaries, individual replicates, pooled patterns and an optional condition comparison. `Pattern` is the five-base string, `Count` its read count and `Num_edits` its number of G calls. At each site, A, G and Other counts sum to N. |
| `editing_single_base/GROUP_single_base_individual.tsv` | Library-level rows indexed by Condition, Replicate and Position, with A/C/G/T/N counts, percentages and callable depth (`Total`). |
| `editing_single_base/GROUP_single_base_merged.tsv` | Site counts and percentages pooled within each filename-defined condition. |
| `editing_single_base/GROUP_single_base_comprehensive.xlsx` | Individual and pooled results by position. In Summary, `Mean_A->G_editing` is the arithmetic mean of the five position percentages. |
| `editing_effi_base_reads_level/GROUP_ID_AG_counts.xlsx` | Summary gives both efficiencies. Individual_Reads lists read identifiers, counts, patterns and status. Editing_Distribution counts status categories. |

In step 09, the summary's unedited count requires five A calls. The distribution labels any read with no G as unedited, including reads with other bases. These counts can therefore differ.

## Limitations and data availability

* **Raw reads.** The original paired-end FASTQs were unavailable for independent end-to-end validation. Independent checks began with archived merged FASTQs. Merged reads alone cannot establish the fraction of failed merges or the effects of overlap correction on individual calls.
* **Grouping.** Step 06 recognises controls first, then blast, tube, MOI and clone labels. Unmatched names retain the library prefix. Step 07 uses blast, tube, MOI and clone labels without a separate control rule and pools unmatched names as `unknown`. Check the Condition column in both analyses. Pooled percentages weight libraries by depth. Filenames alone do not establish biological replication.
* **Overlapping collections.** The original collections contain 62 and 42 library entries, including nine shared libraries. Analyse each collection separately to reproduce its tables. Count each of the 95 unique libraries once in any combined summary.
* **Undefined estimates.** In steps 06 and 07, a zero denominator can produce a displayed zero. Treat these rates as missing. In step 09, if complete reads exist but none of their calls is A or G, only the A/G efficiency is unavailable. A measured zero with a positive denominator remains `0.00%`.
* **Interpretation.** The scripts assume usable sequence and qualities. The MAPQ lower bound admits 255, which denotes unavailable mapping quality. No duplicate removal or molecule-level correction is applied. G frequencies describe observed substitutions in retained reads.
* **Testing.** After the technical corrections, the scripts were reviewed and checked for syntax, but not rerun end to end on new sequencing data. The analytical code paths are those used for the manuscript.
* **Access.** This repository distributes scripts and documentation. Sequencing reads, alignments, the reference FASTA, identifiers and original output tables require separate authorisation. Keep regenerated outputs private, particularly worksheets containing read identifiers.
