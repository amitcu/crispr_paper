# CRISPR Paper

This repository contains materials and analysis for the CRISPR research paper.

## Overview

[Add a brief description of your paper and research here]

## Structure

- `data/` - Raw and processed data files
- `analysis/` - Analysis scripts and notebooks
- `figures/` - Generated figures and plots
- `manuscript/` - Paper drafts and related documents
- `supplements/` - Supplementary materials

## Data Processing Pipeline

### 1. Joining Paired-End Reads

Raw paired-end sequencing FASTQ files were joined using `fastq-join` from ea-utils.

**Tool:** `fastq-join` (ea-utils v1.1.2 or later)

**Reference:** Erik Aronesty (2011). ea-utils: "Command-line tools for processing biological sequencing data"  
GitHub: https://github.com/ExpressionAnalysis/ea-utils


### 2. Custom Amplicon-Analysis Pipeline

The joined files were processed using a dedicated Python script `cril_analyzer.py`

**Pipeline Overview:**

1. **Reference Window Extraction**: For each target, a 100bp window around the break site is extracted from the reference amplicon

2. **Read Capture**: Using 12bp indexes from the ends of the reference window, relevant regions are extracted from the sequencing reads

3. **Mutation Classification**: Pair-wise alignment between the reference and read sequences allows classification of:
   - Wild type (WT)
   - Insertions
   - Deletions
   - Substitutions

4. **Output Generation**:
   - Summary tables with counts for each mutation type (WT, insertion, deletion)
   - Detailed tables with specific counts of each unique mutation event (which bases were inserted or deleted)

These outputs are used for downstream normalization and analysis.

## Getting Started

[Add instructions for reproducing your analysis]

## Requirements

### Software Dependencies

- **ea-utils** (v1.1.2 or later) - For joining paired-end FASTQ files
  - Available at: https://github.com/ExpressionAnalysis/ea-utils
  
[List additional software dependencies and versions]

## Citation

[Add citation information when available]