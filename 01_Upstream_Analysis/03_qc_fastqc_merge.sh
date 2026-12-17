#!/bin/bash
# Inspect merged read quality.
# Requires Bash and FastQC, optional MultiQC.
# Input: 03_fastp_merge_data/GROUP/*_merged.fastq.gz
# Output: 05_qc_fastqc_merge_out reports and logs
# Two threads per FastQC call.

# ============ Configuration ============
MERGED_DATA_DIR="../03_fastp_merge_data"
OUTPUT_DIR="../05_qc_fastqc_merge_out"
LOG_FILE="${OUTPUT_DIR}/fastqc_merged_master.log"

# Stop early if FastQC is unavailable instead of reporting failed runs.
if ! command -v fastqc &> /dev/null; then
    echo "ERROR: fastqc not found on PATH" >&2
    exit 1
fi

# Create main output directory
mkdir -p "$OUTPUT_DIR"

echo "========================================"
echo "FastQC Analysis on Merged Reads"
echo "========================================"
echo "Start time: $(date)"
echo "Input directory: ${MERGED_DATA_DIR}"
echo "Output directory: ${OUTPUT_DIR}"
echo ""

# Initialize master log
echo "FastQC Analysis Log - Merged Reads" > "$LOG_FILE"
echo "Started at $(date)" >> "$LOG_FILE"
echo "======================================" >> "$LOG_FILE"
echo "" >> "$LOG_FILE"

# Counters
total_samples=0
total_merged_files=0

# ============ Process each sample directory ============
for SAMPLE_DIR in ${MERGED_DATA_DIR}/*/; do
    # Check if it's a directory
    if [ ! -d "$SAMPLE_DIR" ]; then
        continue
    fi
    
    # Extract sample name
    SAMPLE=$(basename "$SAMPLE_DIR")
    
    # Skip logs directory
    if [ "$SAMPLE" == "logs" ]; then
        continue
    fi
    
    # Count merged files
    merged_count=$(find "$SAMPLE_DIR" -name "*_merged.fastq.gz" -type f | wc -l)
    
    if [ $merged_count -eq 0 ]; then
        echo "Warning: No merged files found in ${SAMPLE}, skipping..."
        continue
    fi
    
    total_samples=$((total_samples + 1))
    
    echo "========================================"
    echo "Processing Sample ${total_samples}: ${SAMPLE}"
    echo "========================================"
    echo "  Location: ${SAMPLE_DIR}"
    echo "  Merged files found: ${merged_count}"
    
    # Create sample-specific output directory
    SAMPLE_OUTPUT="${OUTPUT_DIR}/${SAMPLE}"
    mkdir -p "$SAMPLE_OUTPUT"
    
    # Log to master log
    echo "" >> "$LOG_FILE"
    echo "Sample: ${SAMPLE}" >> "$LOG_FILE"
    echo "  Input directory: ${SAMPLE_DIR}" >> "$LOG_FILE"
    echo "  Output directory: ${SAMPLE_OUTPUT}" >> "$LOG_FILE"
    echo "  Merged files: ${merged_count}" >> "$LOG_FILE"
    
    # Process each merged file in this sample
    file_num=0
    for MERGED_FILE in ${SAMPLE_DIR}/*_merged.fastq.gz; do
        # Check if file exists
        if [ ! -f "$MERGED_FILE" ]; then
            continue
        fi
        
        file_num=$((file_num + 1))
        total_merged_files=$((total_merged_files + 1))
        
        MERGED_NAME=$(basename "$MERGED_FILE")
        echo "  [$file_num/$merged_count] Processing: ${MERGED_NAME}"
        
        # Run FastQC
        fastqc -t 2 -f fastq -o "$SAMPLE_OUTPUT" "$MERGED_FILE" \
            >> "${SAMPLE_OUTPUT}/${SAMPLE}_fastqc.log" 2>&1
        
        # Check if FastQC succeeded
        if [ $? -eq 0 ]; then
            echo "    Completed: ${MERGED_NAME}"
            echo "    OK: ${MERGED_NAME}" >> "$LOG_FILE"
        else
            echo "    FAILED: ${MERGED_NAME}"
            echo "    FAILED: ${MERGED_NAME}" >> "$LOG_FILE"
        fi
    done
    
    echo "  Completed: ${SAMPLE} (${file_num} files)"
    echo ""
done

# ============ Summary ============
echo "========================================"
echo "FastQC Analysis Complete"
echo "========================================"
echo "Total samples processed: ${total_samples}"
echo "Total merged files processed: ${total_merged_files}"
echo "End time: $(date)"
echo ""

# Write summary to master log
echo "" >> "$LOG_FILE"
echo "======================================" >> "$LOG_FILE"
echo "Summary:" >> "$LOG_FILE"
echo "  Total samples: ${total_samples}" >> "$LOG_FILE"
echo "  Total merged files: ${total_merged_files}" >> "$LOG_FILE"
echo "  Finished at $(date)" >> "$LOG_FILE"
echo "======================================" >> "$LOG_FILE"

# ============ Generate MultiQC Reports ============
echo "========================================"
echo "Generating MultiQC Reports"
echo "========================================"

if command -v multiqc &> /dev/null; then
    # Individual sample reports
    echo "Generating individual sample reports..."
    for SAMPLE_DIR in ${OUTPUT_DIR}/*/; do
        if [ ! -d "$SAMPLE_DIR" ]; then
            continue
        fi
        
        SAMPLE=$(basename "$SAMPLE_DIR")
        
        # Check if there are FastQC results
        fastqc_count=$(find "$SAMPLE_DIR" -name "*_fastqc.zip" | wc -l)
        
        if [ $fastqc_count -gt 0 ]; then
            echo "  - ${SAMPLE}..."
            multiqc "$SAMPLE_DIR" \
                -o "$SAMPLE_DIR" \
                -n "${SAMPLE}_multiqc_report" \
                -i "FastQC Report - ${SAMPLE} (Merged Reads)" \
                --force \
                --quiet
            
            if [ $? -eq 0 ]; then
                echo "    ${SAMPLE_DIR}/${SAMPLE}_multiqc_report.html"
            fi
        fi
    done
    
    echo ""
    echo "Generating combined report for all samples..."
    
    # Combined report for all samples
    multiqc "$OUTPUT_DIR" \
        -o "$OUTPUT_DIR" \
        -n "ALL_MERGED_READS_multiqc_report" \
        -i "FastQC Report - All Samples (Merged Reads)" \
        -b "Quality control of merged reads from all samples after fastp merging" \
        --force
    
    echo "Combined report: ${OUTPUT_DIR}/ALL_MERGED_READS_multiqc_report.html"
else
    echo "Warning: MultiQC not available. Skipping MultiQC report generation."
fi

echo ""
echo "========================================"
echo "All Results Summary"
echo "========================================"
echo "Results location: ${OUTPUT_DIR}"
echo ""
echo "Individual sample reports:"
for SAMPLE_DIR in ${OUTPUT_DIR}/*/; do
    if [ -d "$SAMPLE_DIR" ]; then
        SAMPLE=$(basename "$SAMPLE_DIR")
        REPORT="${SAMPLE_DIR}/${SAMPLE}_multiqc_report.html"
        if [ -f "$REPORT" ]; then
            echo "  - ${SAMPLE}: ${SAMPLE}_multiqc_report.html"
        fi
    fi
done
echo ""
echo "Combined report:"
echo "  - ALL_MERGED_READS_multiqc_report.html"
echo ""
echo "Master log file: ${LOG_FILE}"
echo ""
echo "Done!"
