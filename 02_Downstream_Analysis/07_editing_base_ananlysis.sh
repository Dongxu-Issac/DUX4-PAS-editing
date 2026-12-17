#!/bin/bash
# Calculate editing independently at each target and plot the results.
# Requires Bash and Python 3, pysam, pandas, NumPy, openpyxl, matplotlib, seaborn.
# Input: Indexed *.filtered.bam files
# Output: results/editing_single_base TSV, Excel, PDF and PNG files
# Per-site Q30 calls at MAPQ 30 or higher.


ALIGN_DIR="../07_alignment_merged_filter"
OUTPUT_DIR="../results/editing_single_base"
SCRIPT="./analyze_position_specific_editing.py"

mkdir -p "${OUTPUT_DIR}"

echo "Analyzing single base editing efficiency..."

for SAMPLE_DIR in ${ALIGN_DIR}/*/; do
    SAMPLE=$(basename "$SAMPLE_DIR")
    
    if [[ "$SAMPLE" == "logs" || "$SAMPLE" == "stats" ]]; then
        continue
    fi
    
    echo "========================================"
    echo "Sample: ${SAMPLE}"
    echo "========================================"
    
    python "${SCRIPT}" \
        --input "${SAMPLE_DIR}" \
        --output "${OUTPUT_DIR}/${SAMPLE}_single_base"
    
    if [ $? -eq 0 ]; then
        echo "  Success: ${SAMPLE}"
    else
        echo "  FAILED: ${SAMPLE}"
    fi
    
    echo ""
done

echo "All samples processed!"
ls -lh "${OUTPUT_DIR}"
