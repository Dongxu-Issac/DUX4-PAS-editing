#!/bin/bash
# Repeat alignment and partition records by CIGAR length and NM.
# Requires Bash and BWA, GNU awk as awk, samtools.
# Input: Merged FASTQs and the same reference as step 04
# Output: 07_alignment_merged_filter filtered and trashed BAMs, indexes and statistics
# At least 200 paired columns and NM from 0 to 20 inclusive.

# ============ Configuration ============
MERGED_DIR="../03_fastp_merge_data"
ALIGN_DIR="../07_alignment_merged_filter"
REF="./DUX4_PAS_seq/DUX4_PAS_Unedited.fasta"

# Filtering parameters
MIN_ALIGNED_LENGTH=200
MAX_NM=20
THREADS=4

# Report a failure in any part of a pipe, such as BWA before AWK.
set -o pipefail

# Stop early if a required tool is unavailable.
for TOOL in bwa samtools; do
    if ! command -v "$TOOL" &> /dev/null; then
        echo "ERROR: ${TOOL} not found on PATH" >&2
        exit 1
    fi
done
# The filter uses the three-argument match() of GNU awk. BSD and mawk versions fail.
if ! awk --version 2>/dev/null | grep "GNU Awk" > /dev/null; then
    echo "ERROR: 'awk' must be GNU awk (gawk). Put gawk first on PATH as awk." >&2
    exit 1
fi

# Percentage with two decimals, or NA when the denominator is zero.
pct() {
    if [ "$2" -gt 0 ]; then
        awk -v a="$1" -v b="$2" 'BEGIN {printf "%.2f", a*100/b}'
    else
        echo "NA"
    fi
}

# Create directories
mkdir -p "${ALIGN_DIR}"
LOGS_DIR="${ALIGN_DIR}/logs"
STATS_DIR="${ALIGN_DIR}/stats"
mkdir -p "${LOGS_DIR}"
mkdir -p "${STATS_DIR}"

MASTER_LOG="${LOGS_DIR}/bwa_filter_master.log"

# ============ Start ============
echo "========================================"
echo "BWA Alignment with Dual Output"
echo "========================================"
echo "Start time: $(date)"
echo "Reference: ${REF}"
echo "Input: ${MERGED_DIR}"
echo "Output: ${ALIGN_DIR}"
echo ""
echo "Filter Parameters:"
echo "  Min aligned length: ${MIN_ALIGNED_LENGTH} bp"
echo "  Max NM (edit distance): ${MAX_NM}"
echo "  Threads: ${THREADS}"
echo ""

# Check reference
if [ ! -f "${REF}" ]; then
    echo "ERROR: Reference not found: ${REF}"
    exit 1
fi

if [ ! -f "${REF}.bwt" ]; then
    echo "Creating BWA index..."
    bwa index "${REF}"
fi

# Initialize master log
echo "BWA Alignment with Filtering - Dual Output" > "$MASTER_LOG"
echo "Started at $(date)" >> "$MASTER_LOG"
echo "Reference: ${REF}" >> "$MASTER_LOG"
echo "Min aligned length: ${MIN_ALIGNED_LENGTH}" >> "$MASTER_LOG"
echo "Max NM: ${MAX_NM}" >> "$MASTER_LOG"
echo "======================================" >> "$MASTER_LOG"
echo "" >> "$MASTER_LOG"

# Counters
total_samples=0
total_files=0
total_reads_input=0
total_reads_filtered=0
total_reads_trashed=0

# ============ Process each sample directory ============
for SAMPLE_DIR in ${MERGED_DIR}/*/; do
    if [ ! -d "$SAMPLE_DIR" ]; then
        continue
    fi
    
    SAMPLE=$(basename "$SAMPLE_DIR")
    
    # Skip logs
    if [ "$SAMPLE" == "logs" ]; then
        continue
    fi
    
    # Count merged files
    merged_count=$(find "$SAMPLE_DIR" -name "*_merged.fastq.gz" -type f | wc -l)
    
    if [ $merged_count -eq 0 ]; then
        echo "Warning: No merged files in ${SAMPLE}, skipping..."
        continue
    fi
    
    total_samples=$((total_samples + 1))
    
    echo "========================================"
    echo "Processing Sample ${total_samples}: ${SAMPLE}"
    echo "========================================"
    echo "  Location: ${SAMPLE_DIR}"
    echo "  Files: ${merged_count}"
    
    # Create sample output directories
    SAMPLE_OUTPUT="${ALIGN_DIR}/${SAMPLE}"
    mkdir -p "$SAMPLE_OUTPUT"
    
    # Log
    echo "" >> "$MASTER_LOG"
    echo "Sample: ${SAMPLE}" >> "$MASTER_LOG"
    echo "  Input: ${SAMPLE_DIR}" >> "$MASTER_LOG"
    echo "  Output: ${SAMPLE_OUTPUT}" >> "$MASTER_LOG"
    echo "  Files: ${merged_count}" >> "$MASTER_LOG"
    
    # Process each merged file
    file_num=0
    sample_input=0
    sample_filtered=0
    sample_trashed=0
    
    for MERGED_FASTQ in ${SAMPLE_DIR}/*_merged.fastq.gz; do
        if [ ! -f "$MERGED_FASTQ" ]; then
            continue
        fi
        
        file_num=$((file_num + 1))
        total_files=$((total_files + 1))
        
        BASE_NAME=$(basename "$MERGED_FASTQ" _merged.fastq.gz)
        
        echo "  [$file_num/$merged_count] Processing: ${BASE_NAME}"
        
        # Reset per-file counts so a failed conversion cannot reuse the previous file's values.
        filtered_count=0
        trashed_count=0
        
        # Define output files
        FILTERED_BAM="${SAMPLE_OUTPUT}/${BASE_NAME}.filtered.bam"
        TRASHED_BAM="${SAMPLE_OUTPUT}/${BASE_NAME}.trashed.bam"
        FILTERED_SAM="${SAMPLE_OUTPUT}/${BASE_NAME}.filtered.sam"
        TRASHED_SAM="${SAMPLE_OUTPUT}/${BASE_NAME}.trashed.sam"
        BWA_LOG="${SAMPLE_OUTPUT}/${BASE_NAME}.bwa.log"
        STATS_FILE="${STATS_DIR}/${SAMPLE}_${BASE_NAME}.stats.txt"
        
        echo "    - Running BWA MEM..."
        
        # BWA alignment + AWK filtering
        bwa mem -t "${THREADS}" "${REF}" "${MERGED_FASTQ}" 2> "${BWA_LOG}" | \
        awk -v MIN_LEN="${MIN_ALIGNED_LENGTH}" \
            -v MAX_NM="${MAX_NM}" \
            -v out_good="${FILTERED_SAM}" \
            -v out_bad="${TRASHED_SAM}" '
            BEGIN {
                FS=OFS="\t"
                passed=0
                failed=0
            }
            
            # Keep headers in both files
            /^@/ {
                print > out_good
                print > out_bad
                next
            }
            
            # Filter unmapped reads
            {
                flag = $2 + 0
                if ((flag % 8) >= 4) { failed++; next }
                if ($6 == "*") { failed++; next }
            }
            
            # Apply quality filters
            {
                # Calculate aligned length
                total_match = 0
                temp = $6
                while (match(temp, /[0-9]+[MX=]/)) {
                    len = substr(temp, RSTART, RLENGTH - 1)
                    total_match += len
                    temp = substr(temp, RSTART + RLENGTH)
                }
                
                # Extract NM
                nm = -1
                if (match($0, /NM:i:([0-9]+)/, a)) {
                    nm = a[1] + 0
                }
                
                # Apply filters
                if (total_match >= MIN_LEN && nm >= 0 && nm <= MAX_NM) {
                    print $0 > out_good
                    passed++
                } else {
                    print $0 > out_bad
                    failed++
                }
            }
            
            END {
                print "    AWK: " passed " passed, " failed " failed" > "/dev/stderr"
            }
        '
        
        # Check if AWK succeeded
        if [ $? -ne 0 ]; then
            echo "    FAILED: BWA or AWK filtering error (see ${BWA_LOG})"
            echo "    FAILED: ${BASE_NAME} - BWA or AWK error" >> "$MASTER_LOG"
            continue
        fi
        
        # Convert filtered SAM to BAM
        if [ -s "${FILTERED_SAM}" ]; then
            echo "    - Converting filtered reads to BAM..."
            samtools view -bS "${FILTERED_SAM}" | \
                samtools sort -@ "${THREADS}" -o "${FILTERED_BAM}" -
            
            if [ $? -eq 0 ]; then
                samtools index "${FILTERED_BAM}"
                
                # Count filtered reads
                filtered_count=$(samtools view -c "${FILTERED_BAM}")
                sample_filtered=$((sample_filtered + filtered_count))
                total_reads_filtered=$((total_reads_filtered + filtered_count))
                
                echo "    Filtered BAM: ${filtered_count} reads"
            fi
            
            rm -f "${FILTERED_SAM}"
        else
            echo "    ! No reads passed filter"
            filtered_count=0
        fi
        
        # Convert trashed SAM to BAM
        if [ -s "${TRASHED_SAM}" ]; then
            echo "    - Converting trashed reads to BAM..."
            samtools view -bS "${TRASHED_SAM}" | \
                samtools sort -@ "${THREADS}" -o "${TRASHED_BAM}" -
            
            if [ $? -eq 0 ]; then
                samtools index "${TRASHED_BAM}"
                
                # Count trashed reads
                trashed_count=$(samtools view -c "${TRASHED_BAM}")
                sample_trashed=$((sample_trashed + trashed_count))
                total_reads_trashed=$((total_reads_trashed + trashed_count))
                
                echo "    Trashed BAM: ${trashed_count} reads"
            fi
            
            rm -f "${TRASHED_SAM}"
        else
            echo "    ! No reads were trashed"
            trashed_count=0
        fi
        
        # Skipped unmapped and missing-CIGAR records are absent from this denominator.
        # Calculate statistics
        input_count=$((filtered_count + trashed_count))
        sample_input=$((sample_input + input_count))
        total_reads_input=$((total_reads_input + input_count))
        
        if [ $input_count -gt 0 ]; then
            retention_rate=$(awk "BEGIN {printf \"%.2f\", $filtered_count*100/$input_count}")
        else
            retention_rate="0.00"
        fi
        
        echo "    Summary: ${input_count} total, ${filtered_count} kept (${retention_rate}%), ${trashed_count} trashed"
        
        # Write individual file stats
        cat > "${STATS_FILE}" << EOF
File: ${BASE_NAME}
Sample: ${SAMPLE}
----------------------------------------
Input reads:     ${input_count}
Filtered (kept): ${filtered_count} (${retention_rate}%)
Trashed:         ${trashed_count}
----------------------------------------
Filter parameters:
  Min aligned length: ${MIN_ALIGNED_LENGTH} bp
  Max NM: ${MAX_NM}
EOF
        
        # Log to master
        echo "    ${BASE_NAME}: ${input_count} total, ${filtered_count} kept, ${trashed_count} trashed" >> "$MASTER_LOG"
    done
    
    echo ""
    echo "  Sample ${SAMPLE} Summary:"
    echo "    Files processed: ${file_num}"
    echo "    Input reads: ${sample_input}"
    echo "    Filtered (kept): ${sample_filtered}"
    echo "    Trashed: ${sample_trashed}"
    
    if [ $sample_input -gt 0 ]; then
        sample_rate=$(awk "BEGIN {printf \"%.2f\", $sample_filtered*100/$sample_input}")
        echo "    Retention rate: ${sample_rate}%"
    fi
    
    echo "  Completed: ${SAMPLE}"
    echo ""
    
    # Sample summary to log
    echo "  Summary: ${file_num} files, ${sample_input} reads, ${sample_filtered} kept ($(pct $sample_filtered $sample_input)%)" >> "$MASTER_LOG"
done

# ============ Overall Summary ============
echo "========================================"
echo "BWA Alignment + Filtering Complete"
echo "========================================"
echo "Total samples: ${total_samples}"
echo "Total files: ${total_files}"
echo "Total reads: ${total_reads_input}"
echo "  Filtered (kept): ${total_reads_filtered}"
echo "  Trashed: ${total_reads_trashed}"

if [ $total_reads_input -gt 0 ]; then
    overall_rate=$(awk "BEGIN {printf \"%.2f\", $total_reads_filtered*100/$total_reads_input}")
    echo "  Overall retention: ${overall_rate}%"
fi

echo "End time: $(date)"
echo ""

# Write to master log
echo "" >> "$MASTER_LOG"
echo "======================================" >> "$MASTER_LOG"
echo "Overall Summary:" >> "$MASTER_LOG"
echo "  Samples: ${total_samples}" >> "$MASTER_LOG"
echo "  Files: ${total_files}" >> "$MASTER_LOG"
echo "  Total reads: ${total_reads_input}" >> "$MASTER_LOG"
echo "  Filtered (kept): ${total_reads_filtered} ($(pct $total_reads_filtered $total_reads_input)%)" >> "$MASTER_LOG"
echo "  Trashed: ${total_reads_trashed}" >> "$MASTER_LOG"
echo "  Finished at $(date)" >> "$MASTER_LOG"
echo "======================================" >> "$MASTER_LOG"

# ============ Generate Summary Report ============
SUMMARY_FILE="${ALIGN_DIR}/filtering_summary.txt"

cat > "${SUMMARY_FILE}" << EOF
BWA Alignment with Dual Output - Summary Report
Generated: $(date)
======================================

Reference: ${REF}
Filter Parameters:
  - Min aligned length: ${MIN_ALIGNED_LENGTH} bp
  - Max NM (edit distance): ${MAX_NM}

Overall Statistics:
  - Samples processed: ${total_samples}
  - Files processed: ${total_files}
  - Total reads: ${total_reads_input}
  - Filtered (kept): ${total_reads_filtered} ($(pct $total_reads_filtered $total_reads_input)%)
  - Trashed: ${total_reads_trashed} ($(pct $total_reads_trashed $total_reads_input)%)

======================================
Per-Sample Statistics:
======================================

EOF

for SAMPLE_DIR in ${ALIGN_DIR}/*/; do
    if [ ! -d "$SAMPLE_DIR" ]; then
        continue
    fi
    
    SAMPLE=$(basename "$SAMPLE_DIR")
    
    # Skip non-sample directories
    if [ "$SAMPLE" == "logs" ] || [ "$SAMPLE" == "stats" ]; then
        continue
    fi
    
    filtered_bams=$(ls ${SAMPLE_DIR}/*.filtered.bam 2>/dev/null | wc -l)
    
    if [ $filtered_bams -eq 0 ]; then
        continue
    fi
    
    echo "" >> "${SUMMARY_FILE}"
    echo "Sample: ${SAMPLE}" >> "${SUMMARY_FILE}"
    echo "  Files: ${filtered_bams}" >> "${SUMMARY_FILE}"
    
    sample_total=0
    sample_kept=0
    sample_trash=0
    
    for FILTERED_BAM in ${SAMPLE_DIR}/*.filtered.bam; do
        if [ -f "$FILTERED_BAM" ]; then
            BASE=$(basename "$FILTERED_BAM" .filtered.bam)
            TRASHED_BAM="${SAMPLE_DIR}/${BASE}.trashed.bam"
            
            kept=$(samtools view -c "$FILTERED_BAM" 2>/dev/null || echo 0)
            trashed=$(samtools view -c "$TRASHED_BAM" 2>/dev/null || echo 0)
            total=$((kept + trashed))
            
            sample_total=$((sample_total + total))
            sample_kept=$((sample_kept + kept))
            sample_trash=$((sample_trash + trashed))
            
            if [ $total -gt 0 ]; then
                rate=$(awk "BEGIN {printf \"%.2f\", $kept*100/$total}")
                echo "    ${BASE}: ${total} total, ${kept} kept (${rate}%), ${trashed} trashed" >> "${SUMMARY_FILE}"
            fi
        fi
    done
    
    if [ $sample_total -gt 0 ]; then
        sample_rate=$(awk "BEGIN {printf \"%.2f\", $sample_kept*100/$sample_total}")
        echo "  Total: ${sample_total} reads, ${sample_kept} kept (${sample_rate}%), ${sample_trash} trashed" >> "${SUMMARY_FILE}"
    fi
done

echo "" >> "${SUMMARY_FILE}"
echo "======================================" >> "${SUMMARY_FILE}"
echo "Output Structure:" >> "${SUMMARY_FILE}"
echo "  ${ALIGN_DIR}/" >> "${SUMMARY_FILE}"
echo "    +-- <sample>/" >> "${SUMMARY_FILE}"
echo "    |   +-- <file>.filtered.bam  (kept reads)" >> "${SUMMARY_FILE}"
echo "    |   +-- <file>.trashed.bam   (filtered out)" >> "${SUMMARY_FILE}"
echo "    |   +-- *.bwa.log" >> "${SUMMARY_FILE}"
echo "    +-- logs/" >> "${SUMMARY_FILE}"
echo "    +-- stats/" >> "${SUMMARY_FILE}"
echo "    +-- filtering_summary.txt" >> "${SUMMARY_FILE}"
echo "======================================" >> "${SUMMARY_FILE}"

echo ""
echo "Summary report: ${SUMMARY_FILE}"
echo ""

# ============ Generate MultiQC (optional) ============
if command -v multiqc &> /dev/null; then
    echo "Generating MultiQC report..."
    multiqc "${ALIGN_DIR}" \
        -o "${ALIGN_DIR}" \
        -n "filtered_alignment_multiqc_report" \
        -i "BWA Alignment with Filtering" \
        --force \
        --quiet
    
    if [ $? -eq 0 ]; then
        echo "MultiQC report: ${ALIGN_DIR}/filtered_alignment_multiqc_report.html"
    fi
fi

echo ""
echo "All results saved in:"
echo "  - Filtered BAMs: ${ALIGN_DIR}/<sample>/*.filtered.bam"
echo "  - Trashed BAMs: ${ALIGN_DIR}/<sample>/*.trashed.bam"
echo "  - Summary: ${SUMMARY_FILE}"
echo "  - Logs: ${LOGS_DIR}/"
echo "  - Stats: ${STATS_DIR}/"
echo ""
echo "Done!"