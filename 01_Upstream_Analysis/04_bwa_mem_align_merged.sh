#!/bin/bash
# Index the reference and generate initial alignments.
# Requires Bash and BWA, samtools.
# Input: Merged FASTQs and DUX4_PAS_Unedited.fasta
# Output: 06_alignment_merged sorted BAMs, indexes and flagstat reports
# BWA-MEM with four threads and up to four parallel jobs.

MERGED_DIR="../03_fastp_merge_data"
ALIGN_DIR="../06_alignment_merged"
REF="./DUX4_PAS_seq/DUX4_PAS_Unedited.fasta"
THREADS=4
MAX_PARALLEL=4

# Stop early if BWA or samtools is unavailable.
for TOOL in bwa samtools; do
    if ! command -v "$TOOL" &> /dev/null; then
        echo "ERROR: ${TOOL} not found on PATH" >&2
        exit 1
    fi
done

mkdir -p "${ALIGN_DIR}"

# Check reference
if [ ! -f "${REF}" ]; then
    echo "ERROR: Reference not found: ${REF}"
    exit 1
fi

if [ ! -f "${REF}.bwt" ]; then
    echo "Creating BWA index..."
    bwa index "${REF}"
fi

echo "========================================"
echo "BWA Alignment - Parallel Processing"
echo "========================================"
echo "Start: $(date)"
echo "Parallel jobs: ${MAX_PARALLEL}"
echo ""

# Function to align one file
align_file() {
    local MERGED_FASTQ=$1
    local SAMPLE=$2
    local REF=$3
    local THREADS=$4
    local ALIGN_DIR=$5
    
    local SAMPLE_OUTPUT="${ALIGN_DIR}/${SAMPLE}"
    mkdir -p "$SAMPLE_OUTPUT"
    
    local BASE_NAME=$(basename "$MERGED_FASTQ" _merged.fastq.gz)
    local SORTED_BAM="${SAMPLE_OUTPUT}/${BASE_NAME}.sorted.bam"
    local FLAGSTAT="${SAMPLE_OUTPUT}/${BASE_NAME}.flagstat.txt"
    local BWA_LOG="${SAMPLE_OUTPUT}/${BASE_NAME}.bwa.log"
    
    echo "Aligning: ${SAMPLE}/${BASE_NAME}"
    
    # Report a failure in any part of the pipe, not only in samtools sort.
    set -o pipefail
    bwa mem -t ${THREADS} "${REF}" "${MERGED_FASTQ}" 2> "${BWA_LOG}" | \
        samtools view -bS - | \
        samtools sort -@ ${THREADS} -o "${SORTED_BAM}" -
    
    if [ $? -eq 0 ]; then
        samtools index "${SORTED_BAM}"
        samtools flagstat "${SORTED_BAM}" > "${FLAGSTAT}"
        echo "  Completed: ${SAMPLE}/${BASE_NAME}"
    else
        echo "  FAILED: ${SAMPLE}/${BASE_NAME} (see ${BWA_LOG})"
    fi
}

export -f align_file
export REF
export THREADS
export ALIGN_DIR

# Collect all merged files with their sample info
for SAMPLE_DIR in ${MERGED_DIR}/*/; do
    if [ ! -d "$SAMPLE_DIR" ]; then
        continue
    fi
    
    SAMPLE=$(basename "$SAMPLE_DIR")
    
    if [ "$SAMPLE" == "logs" ]; then
        continue
    fi
    
    for MERGED_FASTQ in ${SAMPLE_DIR}/*_merged.fastq.gz; do
        if [ -f "$MERGED_FASTQ" ]; then
            echo "$MERGED_FASTQ $SAMPLE"
        fi
    done
done | xargs -P ${MAX_PARALLEL} -n 2 bash -c 'align_file "$1" "$2" "$REF" "$THREADS" "$ALIGN_DIR"' _

echo ""
echo "All alignments complete!"

# Generate summary
SUMMARY_FILE="${ALIGN_DIR}/alignment_summary.txt"
echo "BWA Alignment Summary - $(date)" > "$SUMMARY_FILE"
echo "" >> "$SUMMARY_FILE"

for SAMPLE_DIR in ${ALIGN_DIR}/*/; do
    if [ -d "$SAMPLE_DIR" ]; then
        SAMPLE=$(basename "$SAMPLE_DIR")
        
        echo "Sample: ${SAMPLE}" >> "$SUMMARY_FILE"
        
        for BAM in ${SAMPLE_DIR}/*.sorted.bam; do
            if [ -f "$BAM" ]; then
                FLAGSTAT="${BAM%.sorted.bam}.flagstat.txt"
                if [ -f "$FLAGSTAT" ]; then
                    total=$(grep "in total" "${FLAGSTAT}" | awk '{print $1}')
                    mapped=$(grep "mapped (" "${FLAGSTAT}" | head -1 | awk '{print $1}')
                    echo "  $(basename ${BAM%.sorted.bam}): ${total} total, ${mapped} mapped" >> "$SUMMARY_FILE"
                fi
            fi
        done
        echo "" >> "$SUMMARY_FILE"
    fi
done

# MultiQC
if command -v multiqc &> /dev/null; then
    multiqc "${ALIGN_DIR}" -o "${ALIGN_DIR}" -n "alignment_multiqc_report" --force
fi

echo "Done at $(date)"