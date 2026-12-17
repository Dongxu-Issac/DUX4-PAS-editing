#!/bin/bash
# Summarise complete five-site editing patterns by input group.
# Requires Bash and Python 3, pysam, openpyxl.
# Input: Indexed *.filtered.bam files
# Output: results/editing_pattern TSV and Excel tables
# Five callable positions, MAPQ and base quality at least 30.

ALIGN_DIR="../07_alignment_merged_filter"
OUTPUT_DIR="../results/editing_pattern"
SCRIPT="./analyze_editing_patterns_v1.py"

# Create output directory
mkdir -p "${OUTPUT_DIR}"

echo "Processing all samples with Excel output..."

for SAMPLE_DIR in ${ALIGN_DIR}/*/; do
    SAMPLE=$(basename "$SAMPLE_DIR")
    
    if [[ "$SAMPLE" == "logs" || "$SAMPLE" == "stats" ]]; then
        continue
    fi
    
    echo "========================================"
    echo "Sample: ${SAMPLE}"
    echo "========================================"
    
    # Check for multiple conditions
    blasts_count=$(ls ${SAMPLE_DIR}/*blast*.filtered.bam 2>/dev/null | wc -l)
    tubes_count=$(ls ${SAMPLE_DIR}/*tube*.filtered.bam 2>/dev/null | wc -l)
    
    if [[ $blasts_count -gt 0 && $tubes_count -gt 0 ]]; then
        python "${SCRIPT}" "${SAMPLE_DIR}" \
            --output-dir "${OUTPUT_DIR}" \
            --compare \
            --excel
    else
        python "${SCRIPT}" "${SAMPLE_DIR}" \
            --output-dir "${OUTPUT_DIR}" \
            --excel
    fi
    
    if [ $? -eq 0 ]; then
        echo "  Success: ${SAMPLE}"
    else
        echo "  FAILED: ${SAMPLE}"
    fi
    
    echo ""
done

echo "All samples processed!"
ls -lh "${OUTPUT_DIR}"
