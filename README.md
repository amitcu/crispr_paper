# CRISPR Paper

This repository contains materials and analysis for the CRISPR research paper.

## Overview

[Add a brief description of your paper and research here]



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



### Running CRIL Analyzer

The Python script `cril_analyzer.py` requires three arguments:

**Usage:**
```bash
python cril_analyzer.py <lib_name> <sample_sheet> <data_path>
```

**Arguments:**
- `lib_name` - Library name (must match the input FASTQ file name)
- `sample_sheet` - Path to the sample sheet file
- `data_path` - Full path to the data folder containing the joined FASTQ files

**Example:**
```bash
python cril_analyzer.py my_library sample_sheet.txt /path/to/data/
```

**Test Run:**

Example files for testing the pipeline are available in the `example_run/` folder, including:
- `CRIL_54-Exo.join.fastq.gz` - Example joined FASTQ file
- `sample_sheet.txt` - Sample sheet with library information

To run the example:
```bash
python scripts/cril_analyzer.py CRIL_54-Exo example_run/sample_sheet.txt example_run/
```

See `example_run/README.md` for detailed usage instructions and sample sheet format.

## Example results

Example output files produced by the pipeline are provided in `example_results/`. These include summary tables (counts by mutation type), detailed mutation-event tables, and representative plots or figures to help you inspect and validate pipeline output.

## Requirements

### Software Dependencies

- **Python >=3.10** 

### Python Packages

The following Python packages are required:

```
biopython       1.85
numpy           2.1.3
pandas          2.2.3
```


## Citation

[Add citation information when available]