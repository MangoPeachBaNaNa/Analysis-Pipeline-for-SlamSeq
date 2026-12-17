# Analysis-Pipeline-for-SlamSeq

A Python-based pipeline for estimating RNA half-lives using a hierarchical Bayesian model.

## Installation

Create and activate the Conda environment:

```bash
conda env create -f slamseq.yml
conda activate slamseq
```
## File Format and Requirements

The pipeline requires read-level SLAM-seq data in tsv format.

**Columns**

| Column | Description |
|---|---|
| `Combined_ID` | Transcript_Chr_Strand |
| `Assignment` | spliced (`Spl`) or retained (`Ret`)|
| `Conversions` | Number of observed T>C conversions |
| `Convertable` | Number of convertible sites |
| `Coverage` | Read coverage information. |

Use `rename_file.py` to generate consistent transcript identifiers before running the pipeline.

**File Naming**
Experimental data:
`{prefix}_t{time}_rX.tsv`

For example, `d0_t0_r1.tsv` represents measurements from d0 cells
at time point 0 hours (t0) in biological replicate 1.

No-4sU control data:
`{prefix}_no4su.tsv`

## Analysis Workflow

### Step 1: Filter reads within each replicate.

Process each replicate and combine filtered files into one file:

1. Keep transcripts that have both Spl and Ret reads.
2. Keep transcripts detected across all required time points.
3. Keep only IDs that have at least one positive t0 read in each form.
4. Keep only IDs that have at least min_reads reads in each form at each timepoin (default: 30).

**Input:**
TSV files from a single biological replicate (X), with one file per time point:
- `{prefix}_t{time}_rX.tsv`

**Output:**
A single filtered TSV file combining all time points forreplicate X:
- `{prefix}_rX.tsv`

**Step 2:** Filter transcripts across replicates.
**Step 3:** Estimate background conversion parameters.
**Step 4:** Estimate labelling efficiency.
**Step 5:** Estimate RNA decay rates and half-lives.

## Development Status

This pipeline is currently under development.