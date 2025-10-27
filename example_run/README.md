# Example Run Files

This folder contains example files for testing CRIL analyzer.

## Contents

- `sample_sheet.txt` - Example sample sheet with CRIL_54-Exo library information
- `CRIL_54-Exo.join.fastq.gz` - Example joined FASTQ file (gzipped)

## Sample Sheet Format

The sample sheet is a tab-separated file with the following columns:

- `library name` - Library identifier (must match FASTQ file name)
- `Sample Name` - Sample identifier
- `Guide sequence` - sgRNA sequence (without PAM)
- `Amplicon Primer F` - Forward primer sequence
- `Amplicon Primer R` - Reverse primer sequence
- `Amplicon size` - Expected amplicon size (bp)
- `Amplicon sequence` - Full reference amplicon sequence

## Usage

To test the pipeline with these example files:

```bash
python ../scripts/cril_analyzer.py CRIL_54-Exo sample_sheet.txt /path/to/example_run/
```

Or from the repository root:

```bash
python scripts/cril_analyzer.py CRIL_54-Exo example_run/sample_sheet.txt example_run/
```

## Expected Output

The script will generate:
- Mutation count summary tables
- Detailed indel tables with specific mutation sequences
- Log files in the output directory
