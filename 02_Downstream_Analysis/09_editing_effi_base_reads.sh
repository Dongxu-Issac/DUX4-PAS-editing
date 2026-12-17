#!/bin/bash
# Count A and G across complete reads in each library.
# Requires Bash and Python 3, pysam, pandas, openpyxl.
# Input: Indexed *.filtered.bam files
# Output: results/editing_effi_base_reads_level private workbooks
# MAPQ and base quality at least 30. Read and base denominators differ.

INPUT_DIR="../07_alignment_merged_filter"
OUTPUT_DIR="../results/editing_effi_base_reads_level"
SCRIPT="./count_AG_per_read.py"

mkdir -p "${OUTPUT_DIR}"

echo "Starting comparison analysis..."
echo ""

# Process each sample
for SAMPLE_DIR in "${INPUT_DIR}"/*/; do
    [ -d "$SAMPLE_DIR" ] || continue
    
    SAMPLE=$(basename "$SAMPLE_DIR")
    
    # Skip non-sample directories
    [[ "$SAMPLE" == "logs" ]] || [[ "$SAMPLE" == "stats" ]] && continue
    
    echo "Sample: ${SAMPLE}"
    
    # Process each BAM file in this sample
    for BAM_FILE in "${SAMPLE_DIR}"*.filtered.bam; do
        [ -f "$BAM_FILE" ] || continue
        
        BASENAME=$(basename "$BAM_FILE" .filtered.bam)
        OUTPUT_FILE="${OUTPUT_DIR}/${SAMPLE}_${BASENAME}_AG_counts.xlsx"
        
        echo "  Processing: ${BASENAME}"
        
        python "${SCRIPT}" \
            --bam "$BAM_FILE" \
            --output "$OUTPUT_FILE" 2>&1 | grep -E "Success|Error|Analyzed|Editing"
        
        if [ -f "$OUTPUT_FILE" ]; then
            echo "    Created: $(basename $OUTPUT_FILE)"
        fi
    done
    
    echo ""
done

echo "All done!"
echo "Results in: ${OUTPUT_DIR}"