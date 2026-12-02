# Features affecting Cas9-Induced Editing Efficiency and Patterns in Tomato: Evidence from a Large CRISPR Dataset

This repository contains materials and analysis for the paper "Features affecting Cas9-Induced Editing Efficiency and Patterns in Tomato: Evidence from a Large CRISPR Dataset" 
https://doi.org/10.64898/2026.01.06.696182 

## Overview
CRISPR/Cas9 is a cornerstone of genome editing, yet the determinants of editing efficiency and DNA Double Strand Break (DSB) repair outcomes remain poorly understood, particularly in plants. To address this gap, we generated a dataset of 420 sgRNAs targeting promoters, exons, and introns of 137 genes in tomato protoplasts and quantified editing efficiencies together with ATAC-seq–derived chromatin accessibility and transcriptional states in the same cellular system. Editing efficiency was consistently higher at open chromatin sites and modestly elevated in promoters and introns relative to exons, whereas transcriptional activity did not measurably influence editing outcomes. Additionally, we identified a local genomic effect resulting in less variable editing between sgRNAs targeting the same compared to different genes.  A distinct subset of sgRNAs achieved nearly complete editing, producing long deletions with extended microhomology tracts. These repair footprints closely parallel those observed for high-efficiency guides in human datasets, implicating conserved sequence-driven biases and a predominant role for microhomology-mediated end joining at these sites. Yet, widely used human-trained prediction models failed to rank sgRNA performance in plants, underscoring the limits of cross-species generalization.
This dataset defines how chromatin accessibility, genomic context, and intrinsic sequence characteristics shape Cas9 activity in plants, and provides a resource for improving guide design and advancing mechanistic understanding of plant DNA repair.




**Pipeline Overview:**

1. **Reference Window Extraction**: For each target, a 100bp window around the break site is extracted from the reference amplicon

2. **Read Capture**: Using 12bp indexes from the ends of the reference window, relevant regions are extracted from the sequencing reads

3. **Mutation classification (multi-stage)**

The pipeline performs mutation classification in two main stages, followed by a final characterization step:

- Stage 1 — states:
   - `NA` — problematic or ambiguous reads that are excluded from downstream analyses.
   - `NHEJ` — reads containing an indel (used for downstream indel analyses).
   - `INTACT` — reads without an indel (these reads may contain substitutions; substitutions are detected but ignored for indel counts in this pipeline).
   - `putative DSB` — reads suspected to represent an unrepaired double-strand break; these are not used in downstream analyses.

   These state assignments are summarized in the results file (states table).

- Stage 2 — types:
   - NHEJ reads are further classified by event type: `Del` or `Ins`.
   - INTACT reads are classified as `WT/Sub`. 

   Type-level summaries are written to the `types` results file.

- Final characterization — `mut_name`:
   - For each indel event the base composition determined (e.g., exact inserted sequence or deleted sequence).
   - These per-event mutation names and counts are summarized in the `mut_name` results file and used for downstream normalization, filtering and plotting.

4. **Output Generation**:

The pipeline writes several result files that are used for downstream normalization, filtering and plotting. Key outputs include:

- `states` — per-read state assignment (NA, NHEJ, INTACT, putative DSB). Summarizes which reads are used or excluded from further analysis.
- `types` — type-level classification (Del / Ins for NHEJ; WT/Sub for INTACT). Counts of each type are reported here.
- `mut_name` — final per-event mutation naming with exact base composition for indels (used for event-level summaries and normalization).
- `table_grouped` — a grouped summary table that aggregates identical events and contains the following columns:
   - state - NA, NHEJ, INTACT, putative DSB
   - seq_window - the read sequence in the reference window
   -	count - number of reads with this exact sequence in the wt_seq window
   -	wt_seq - the reference amplicon sequence aligned to the reference window (with - representing insertions)
   -	rgen_seq - the read sequence aligned to the reference window (with - representing deletions)
   -	type - Del, Ins, WT/Sub
   -	mut_name - detailed mutation name with exact base composition (e.g., -ATC for a 3bp deletion of ATC; +GGA for a 3bp insertion of GGA)


These result tables are produced alongside plots and additional summary files in `example_results/` for reference.



### Running CRIL Analyzer

The Python script `cril_analyzer.py` requires three arguments:

**Usage:**
```bash
python cril_analyzer.py <lib_name> <sample_sheet> <fastq>
```

**Arguments:**
- `lib_name` - Library name (must match the input FASTQ file name)
-- `sample_sheet` - Path to the sample sheet file
-- `fastq` - Full path to the joined FASTQ file to analyze (e.g. `my_library.join.fastq` or `my_library.join.fastq.gz`)

**Example:**
```bash
python cril_analyzer.py my_library sample_sheet.txt /path/to/data/my_library.join.fastq.gz
```

**Test Run:**

Example files for testing the pipeline are available in the `example_run/` folder, including:
- `CRIL_54-Exo.join.fastq.gz` - Example joined FASTQ file
- `sample_sheet.txt` - Sample sheet with library information

To run the example:
```bash
python scripts/cril_analyzer.py CRIL_54-Exo example_run/sample_sheet.txt example_run/CRIL_54-Exo.join.fastq.gz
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

Cucuy, A., Ben-Tov, D., Melamed-Bessudo, C., Honig, A., Cohen, B.A. and Levy, A.A. (2026), Features affecting Cas9-induced editing efficiency and patterns in tomato: evidence from a large CRISPR dataset. Plant J, 125: e70809. https://doi.org/10.1111/tpj.70809
