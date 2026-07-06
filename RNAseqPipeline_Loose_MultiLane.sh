#!/bin/bash

# =============================
# RNA-Seq Workflow Script with Trimmed File Handling
# For MacOS switch zcat dependency to gzcat and vice versa for Linux
# conda activate RNAseq_env
# This pipeline is one of my great prides and joys, but in the nature of documenting time and failures, here's a counter!
# Failed attempts = 85
# Time wasted = 468hr 45min
# =============================

# User-defined variables
INPUT_DIR="/media/quanz/Samsung8TB/James/ToleranceSusceptibility/RawData"
OUTPUT_DIR="/media/quanz/8TB_second/James/Finalized_TestOut"
ADAPTER_FILE="/home/quanz/Downloads/James/Trimmed_RNAseq_Annotation/Trimmomatic_Files/TruSeq3-PE.fa"
GENOME_DIR="$OUTPUT_DIR/genome_index"
GENOME_FASTA="/media/quanz/Samsung8TB/James/ToleranceSusceptibility/Reference_Files/GDDH13/GDDH13_1-1_formatted.fasta"
GTF_FILE="/media/quanz/Samsung8TB/James/ToleranceSusceptibility/Reference_Files/GDDH13/gene_models_20170612.gff3"
THREADS=10
TRIMMOMATIC_FILE="/home/quanz/miniconda3/envs/biopython_env/share/trimmomatic-0.39-2/trimmomatic.jar"
LOG_FILE="$OUTPUT_DIR/workflow_log.txt"

# Output directories
FASTQC_OUTPUT="$OUTPUT_DIR/FastQC"
TRIMMED_DIR="$OUTPUT_DIR/Trimmed"
ALIGNMENT_DIR="$OUTPUT_DIR/STAR_alignments"
HTSEQ_OUTPUT_DIR="$OUTPUT_DIR/HTseq_Counts"
MULTIQC_OUTPUT="$OUTPUT_DIR/MultiQC_Report"

# Create output directories if they don't exist
mkdir -p "$FASTQC_OUTPUT" "$TRIMMED_DIR" "$ALIGNMENT_DIR" "$HTSEQ_OUTPUT_DIR" "$MULTIQC_OUTPUT" "$GENOME_DIR"

# Log all outputs
exec > >(tee -a "$LOG_FILE") 2>&1
exec 2>&1

echo "Workflow initiated on $(date)"

# =============================
# Step 0: Dependency Check
# =============================
echo "Step 0: Checking dependencies on $(date)"
dependencies=("java" "zcat" "gunzip" "STAR" "htseq-count")

# Store the current environment name before activating the new one
current_env=$(conda info --envs | grep '*' | awk '{print $1}')

# Activate the Conda environment 'multiqc_env' where multiqc is installed
# conda activate multiqc_env

# Check if dependencies are installed
for tool in "${dependencies[@]}"; do
    if ! command -v "$tool" &>/dev/null; then
        echo "Error: $tool is not installed or not in PATH on $(date)" >&2
        exit 1
    fi
done

# Check if multiqc is available in the activated environment
if ! command -v multiqc &>/dev/null; then
    echo "Error: multiqc is not installed or not in PATH in the 'multiqc_env' environment on $(date)" >&2
    exit 1
fi

echo "All dependencies are available on $(date)"


# =============================
# Step 1: Generate STAR genome index
# =============================
echo "Step 1: Generating STAR genome index on $(date)"
STAR --runMode genomeGenerate \
     --runThreadN "$THREADS" \
     --genomeDir "$GENOME_DIR" \
     --genomeFastaFiles "$GENOME_FASTA" \
     --sjdbGTFfile "$GTF_FILE" \
     --genomeSAindexNbases 9 \
     --outFileNamePrefix "$GENOME_DIR/"

echo "STAR genome index creation completed on $(date)."

# ============================================
# Step 1.5: Merge lane-split FASTQs if needed
# ============================================
echo "Checking for multi-lane FASTQs and merging if needed on $(date)"

mkdir -p "$INPUT_DIR/merged"

# extract sample names WITHOUT lane info
# examples:
#   E-M-1_R1.fastq.gz     -> E-M-1
#   E-M-2_L001_R1.fastq.gz -> E-M-2
sample_list=$(ls "$INPUT_DIR"/*.fastq.gz | \
              sed -E 's/_L[0-9]+_R[12].*//; s/_R[12].*//' | \
              xargs -n1 basename | sort | uniq)

for sample in $sample_list; do
    echo "Processing sample group: $sample"

    # find all R1 and R2 files belonging to this sample
    R1_files=($(ls "$INPUT_DIR"/${sample}*_R1*.fastq.gz 2>/dev/null))
    R2_files=($(ls "$INPUT_DIR"/${sample}*_R2*.fastq.gz 2>/dev/null))

    # if only one file exists, copy it and continue
    if [ ${#R1_files[@]} -eq 1 ] && [ ${#R2_files[@]} -eq 1 ]; then
        echo "Single-lane sample detected for $sample — copying"
        cp "${R1_files[0]}" "$INPUT_DIR/merged/${sample}_R1.fastq.gz"
        cp "${R2_files[0]}" "$INPUT_DIR/merged/${sample}_R2.fastq.gz"
        continue
    fi

    # otherwise merge multiple files
    echo "Merging ${#R1_files[@]} R1 lanes for $sample"
    cat "${R1_files[@]}" > "$INPUT_DIR/merged/${sample}_R1.fastq.gz"

    echo "Merging ${#R2_files[@]} R2 lanes for $sample"
    cat "${R2_files[@]}" > "$INPUT_DIR/merged/${sample}_R2.fastq.gz"
done

# overwrite INPUT_DIR to point to merged files
INPUT_DIR="$INPUT_DIR/merged"
echo "Lane merging complete. Using merged files in: $INPUT_DIR"

# =============================
# Step 2: Run FastQC on raw .fastq.gz files
# =============================
echo "Step 2: Running FastQC on raw files on $(date)"
for file in "$INPUT_DIR"/*.fastq.gz; do
    echo "Running FastQC on $file"
    fastqc -t "$THREADS" -o "$FASTQC_OUTPUT" "$file"
done
echo "FastQC on raw files completed on $(date)."

# =============================
# Step 3: Trimming
# =============================
echo "Step 3: Trimming paired-end files on $(date)"

sample_prefixes=$(ls "$INPUT_DIR" | grep -oE '^[^_]+' | sort | uniq)

for sample in $sample_prefixes; do
    echo "Processing sample: $sample on $(date)"

    R1="$INPUT_DIR/${sample}_R1.fastq.gz"
    R2="$INPUT_DIR/${sample}_R2.fastq.gz"

    if [ ! -f "$R1" ] || [ ! -f "$R2" ]; then
        echo "Missing R1 or R2 for $sample — skipping"
        continue
    fi

    trimmed_R1="$TRIMMED_DIR/${sample}_R1_paired.fastq.gz"
    trimmed_R2="$TRIMMED_DIR/${sample}_R2_paired.fastq.gz"
    unpaired_R1="$TRIMMED_DIR/${sample}_R1_unpaired.fastq.gz"
    unpaired_R2="$TRIMMED_DIR/${sample}_R2_unpaired.fastq.gz"
    echo "Trimming $sample on $(date)"
    java -Xms4g -Xmx8g -jar "$TRIMMOMATIC_FILE" PE -threads "$THREADS" \
        "$R1" "$R2" \
        "$trimmed_R1" "$unpaired_R1" \
        "$trimmed_R2" "$unpaired_R2" \
        ILLUMINACLIP:"$ADAPTER_FILE":2:30:10 \
        LEADING:3 TRAILING:3 SLIDINGWINDOW:4:20 MINLEN:45

done

# =============================
# Step 4: FastQC on trimmed files
# =============================
echo "Running FastQC on trimmed files on $(date)"

for file in "$TRIMMED_DIR"/*_R1_paired.fastq.gz "$TRIMMED_DIR"/*_R2_paired.fastq.gz; do
    fastqc -t "$THREADS" -o "$FASTQC_OUTPUT" "$file"
done

echo "FastQC on trimmed files completed on $(date)"

# =============================
# Step 5: STAR Alignment
# I decompress to run STAR. I know it should handle .gz but for whatever reason it doesn't
# I've spent way too long troubleshooting it, so if you solve it please email me, James Standish
# =============================
echo "Running STAR alignment on $(date)"

for R1_paired in "$TRIMMED_DIR"/*_R1_paired.fastq.gz; do
    sample=$(basename "$R1_paired" "_R1_paired.fastq.gz")
    R2_paired="$TRIMMED_DIR/${sample}_R2_paired.fastq.gz"
    PREFIX="$ALIGNMENT_DIR/${sample}_"

    if [ ! -f "$R2_paired" ]; then
        echo "Missing R2 for $sample — skipping"
        continue
    fi

    # unique temp dir per sample
    TMP_DIR="/tmp/STAR_${sample}_tmp"

    # must NOT already exist
    rm -rf "$TMP_DIR"

    # Decompress for STAR
    R1_decompressed="$TRIMMED_DIR/${sample}_R1.fastq"
    R2_decompressed="$TRIMMED_DIR/${sample}_R2.fastq"

    echo "Decompressing files for $sample on $(date)"
    gunzip -c "$R1_paired" > "$R1_decompressed"
    gunzip -c "$R2_paired" > "$R2_decompressed"

    echo "Aligning $sample with STAR on $(date)"
    STAR --runThreadN "$THREADS" \
         --genomeDir "$GENOME_DIR" \
         --readFilesIn "$R1_decompressed" "$R2_decompressed" \
         --outFileNamePrefix "$PREFIX" \
         --outTmpDir "$TMP_DIR"

    rm -f "$R1_decompressed" "$R2_decompressed"
    rm -rf "$TMP_DIR"
done

# =============================
# Step 6: HTSeq Quantification
# =============================
echo "Step 6: Running HTSeq quantification on $(date)"

for alignment_file in "$ALIGNMENT_DIR"/*_Aligned.out.sam; do
    sample=$(basename "$alignment_file" "_Aligned.out.sam")
    OUTPUT_FILE="$HTSEQ_OUTPUT_DIR/${sample}_htseq.txt"

    echo "Quantifying $sample with HTSeq on $(date)"
    htseq-count --idattr=ID --stranded=no --type=gene "$alignment_file" "$GTF_FILE" > "$OUTPUT_FILE" 2>> "$LOG_FILE"

    if [ $? -ne 0 ]; then
        echo "HTSeq failed for sample $sample. Check logs for details on $(date)"
    else
        echo "HTSeq completed successfully for $sample on $(date)"
    fi
done

# =============================
# Step 7: Generate MultiQC Report
# =============================
echo "Step 7: Generating MultiQC report on $(date)"

# Activate the Conda environment for MultiQC only if conlicts arise
# echo "Activating Conda environment: multiqc_env"
# source activate multiqc_env

if ls "$FASTQC_OUTPUT"/*.html "$ALIGNMENT_DIR"/*.final.out "$HTSEQ_OUTPUT_DIR"/*.txt &>/dev/null; then
    multiqc --interactive "$FASTQC_OUTPUT" "$ALIGNMENT_DIR" "$HTSEQ_OUTPUT_DIR" -o "$MULTIQC_OUTPUT"
    echo "MultiQC report generated in $MULTIQC_OUTPUT on $(date)"
else
    echo "No input files found for MultiQC. Skipping report generation on $(date)"
fi

echo "Workflow completed on $(date)"


