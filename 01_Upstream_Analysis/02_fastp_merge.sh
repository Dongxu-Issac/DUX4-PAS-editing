#!/bin/bash
# Merge paired reads with overlap correction.
# Requires Bash and fastp, optional MultiQC.
# Input: Paired *_R1_001.fastq.gz and *_R2_001.fastq.gz
# Output: 03_fastp_merge_data reads and 04_qc_fastp_merge_out reports
# Q20, at most 20% unqualified, length settings 250–350, two threads.

RAW_DATA_DIR="../01_raw_data"
OUTPUT_DATA_DIR="../03_fastp_merge_data"
QC_OUTPUT_DIR="../04_qc_fastp_merge_out"
MAX_PARALLEL=4  # processing 4 samples at once

# Stop early if fastp is unavailable instead of reporting empty completions.
if ! command -v fastp &> /dev/null; then
    echo "ERROR: fastp not found on PATH" >&2
    exit 1
fi

mkdir -p "$OUTPUT_DATA_DIR"
mkdir -p "$QC_OUTPUT_DIR"

echo "Fastp Merging Started at $(date)"
echo "Using parallel processing: ${MAX_PARALLEL} jobs"
echo ""

# Function to process one pair
process_pair() {
    local R1=$1
    local R2=$2
    local SAMPLE=$3
    local SAMPLE_OUTPUT="${OUTPUT_DATA_DIR}/${SAMPLE}"
    local SAMPLE_QC="${QC_OUTPUT_DIR}/${SAMPLE}"
    
    mkdir -p "$SAMPLE_OUTPUT"
    mkdir -p "$SAMPLE_QC"
    
    BASE_NAME=$(basename "$R1" _R1_001.fastq.gz)
    
    echo "Processing: ${BASE_NAME}"
    
    # fastp writes its report to standard error, so both streams go to the log.
    fastp \
        -i "$R1" \
        -I "$R2" \
        -o "${SAMPLE_OUTPUT}/${BASE_NAME}_R1_unmerged.fastq.gz" \
        -O "${SAMPLE_OUTPUT}/${BASE_NAME}_R2_unmerged.fastq.gz" \
        --merged_out "${SAMPLE_OUTPUT}/${BASE_NAME}_merged.fastq.gz" \
        --json "${SAMPLE_QC}/${BASE_NAME}_fastp.json" \
        --html "${SAMPLE_QC}/${BASE_NAME}_fastp.html" \
        --merge \
        --correction \
        --qualified_quality_phred 20 \
        --unqualified_percent_limit 20 \
        --length_required 250 \
        --length_limit 350 \
        --thread 2 \
        > "${SAMPLE_OUTPUT}/${BASE_NAME}_fastp.log" 2>&1
    
    if [ $? -eq 0 ]; then
        echo "Completed: ${BASE_NAME}"
    else
        echo "FAILED: ${BASE_NAME} (see ${SAMPLE_OUTPUT}/${BASE_NAME}_fastp.log)"
    fi
}

export -f process_pair
export OUTPUT_DATA_DIR
export QC_OUTPUT_DIR

# Process all samples and pairs
for SAMPLE_DIR in ${RAW_DATA_DIR}/*/; do
    SAMPLE=$(basename "$SAMPLE_DIR")
    
    # Reserve stdout for the three fields consumed by xargs.
    echo "Processing sample: ${SAMPLE}" >&2
    
    # Find all R1/R2 pairs and process in parallel
    for R1 in ${SAMPLE_DIR}/*_R1_001.fastq.gz; do
        if [ -f "$R1" ]; then
            R2="${R1/_R1_001.fastq.gz/_R2_001.fastq.gz}"
            
            if [ -f "$R2" ]; then
                # Add to parallel queue
                echo "$R1 $R2 $SAMPLE"
            fi
        fi
    done
done | xargs -P ${MAX_PARALLEL} -n 3 bash -c 'if [ "$#" -eq 3 ]; then process_pair "$@"; fi' _

echo ""
echo "All processing complete!"

# Generate MultiQC
if command -v multiqc &> /dev/null; then
    multiqc "$QC_OUTPUT_DIR" -o "$QC_OUTPUT_DIR" -n "fastp_merge_multiqc_report" --force
fi

echo "Done at $(date)"
