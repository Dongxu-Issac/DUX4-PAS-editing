#!/bin/bash
# Check quality before merging.
# Requires Bash and FastQC, optional MultiQC.
# Input: 01_raw_data/GROUP/*.fastq.gz
# Output: 02_qc_raw_out reports and logs
# Two FastQC threads and up to four groups at once.

RAW_DATA_DIR="../01_raw_data"
OUTPUT_DIR="../02_qc_raw_out"
LOG_FILE="${OUTPUT_DIR}/01_fastqc_master.log"
MAX_PARALLEL=4

# Stop early if FastQC is unavailable instead of reporting empty completions.
if ! command -v fastqc &> /dev/null; then
    echo "ERROR: fastqc not found on PATH" >&2
    exit 1
fi

mkdir -p "$OUTPUT_DIR"

echo "========================================"
echo "FastQC Analysis Started"
echo "========================================"
echo "Start time: $(date)"
echo "Parallel jobs: ${MAX_PARALLEL}"
echo ""

# Function to process one sample
process_sample() {
    local SAMPLE_DIR=$1
    local OUTPUT_DIR=$2
    local SAMPLE=$(basename "$SAMPLE_DIR")
    local SAMPLE_OUTPUT="${OUTPUT_DIR}/${SAMPLE}"
    
    mkdir -p "$SAMPLE_OUTPUT"
    
    echo "Processing ${SAMPLE}..."
    
    # Count successful and failed FastQC runs separately
    local file_count=0
    local failed_count=0
    
    # Run FastQC
    for FASTQ in ${SAMPLE_DIR}/*.fastq.gz; do
        if [ -f "$FASTQ" ]; then
            if fastqc -t 2 -f fastq -o "$SAMPLE_OUTPUT" "$FASTQ" \
                >> "${SAMPLE_OUTPUT}/${SAMPLE}_fastqc.log" 2>&1; then
                file_count=$((file_count + 1))
            else
                failed_count=$((failed_count + 1))
                echo "  FAILED: FastQC on $(basename "$FASTQ") (see ${SAMPLE}_fastqc.log)"
            fi
        fi
    done
    
    echo "  Completed: ${SAMPLE} (${file_count} files, ${failed_count} failed)"
    
    # Generate individual MultiQC report for this sample
    if command -v multiqc &> /dev/null; then
        echo "  Generating MultiQC for ${SAMPLE}..."
        multiqc "$SAMPLE_OUTPUT" \
            -o "$SAMPLE_OUTPUT" \
            -n "${SAMPLE}_multiqc_report" \
            --force \
            --quiet \
            >> "${SAMPLE_OUTPUT}/${SAMPLE}_multiqc.log" 2>&1
        
        if [ $? -eq 0 ]; then
            echo "  MultiQC report: ${SAMPLE_OUTPUT}/${SAMPLE}_multiqc_report.html"
        fi
    fi
}

export -f process_sample
export OUTPUT_DIR

# Process all samples in parallel
find ${RAW_DATA_DIR} -maxdepth 1 -mindepth 1 -type d | \
    xargs -I {} -P ${MAX_PARALLEL} bash -c 'process_sample "{}" "$OUTPUT_DIR"'

echo ""
echo "========================================"
echo "Generating Combined MultiQC Report"
echo "========================================"

# Generate overall MultiQC report (all samples combined)
if command -v multiqc &> /dev/null; then
    echo "Scanning all samples..."
    multiqc "$OUTPUT_DIR" \
        -o "$OUTPUT_DIR" \
        -n "ALL_SAMPLES_multiqc_report" \
        --force \
        -i "Raw Data QC - All Samples" \
        -b "Combined quality control report for all samples"
    
    echo "Combined report: ${OUTPUT_DIR}/ALL_SAMPLES_multiqc_report.html"
else
    echo "Warning: MultiQC not available"
fi

echo ""
echo "========================================"
echo "Analysis Complete"
echo "========================================"
echo "End time: $(date)"
echo ""
echo "Results structure:"
echo "  - Individual sample reports: ${OUTPUT_DIR}/<sample>/<sample>_multiqc_report.html"
echo "  - Combined report: ${OUTPUT_DIR}/ALL_SAMPLES_multiqc_report.html"