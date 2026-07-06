# Project Overview

This repository contains the analysis pipeline and plotting scripts used to process RNA-seq data and generate the figures for this project on cultivar-specific defense responses to chemical elicitation in apple.

## Workflow Summary

The analysis begins with raw paired-end RNA-seq reads deposited in **NCBI BioProject accession PRJNA1478997**. These reads are processed using the shell script:

`RNAseqPipeline_Loose_MultiLane.sh`

For this script, set `Input_Dir` to the directory containing the raw RNA-seq reads. The pipeline performs read quality control, adapter trimming with Trimmomatic using the `TruSeq3-PE.fa` adapter file, alignment to the apple reference genome, and generation of HTSeq read counts.

The reference genome and annotation files used in this workflow should be downloaded from:

https://www.rosaceae.org/species/malus/malus_x_domestica/genome_GDDH13_v1.1

After the RNA-seq pipeline is complete, the resulting `HTseq_Counts` directory is used as input for:

`DeSeq2_FinalScript.R`

This script performs differential expression analysis and downstream transcriptomic comparisons.

## qPCR Validation and Figure Scripts

The following plotting scripts and input files are included in the repository for figure generation and validation analyses:

* `PR2_qPCRValidation_BarPlot.R`
  Uses `Figure1_qPCRData_InputDataFile.tsv`

* `BoxPlotFieldSeason.R.r`
  Uses `DiseaseAssayPlotInput.tsv`

* `TissueSpecific_Plot.R`
  Uses `Figure6_TissueSpecific_PlotInput.tsv`

## Repository Contents

This repository is organized to support reproducible RNA-seq processing, differential expression analysis, qPCR validation, and figure generation for the manuscript.
