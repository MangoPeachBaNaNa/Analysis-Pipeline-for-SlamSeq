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

**Columns:**

| Column | Description |
|---|---|
| `Combined_ID` | Transcript_Chr_Strand |
| `Assignment` | spliced (`Spl`) or retained (`Ret`)|
| `Conversions` | Number of observed T>C conversions |
| `Convertable` | Number of convertible sites |
| `Coverage` | Read coverage information. |

**File Naming:**

Experimental data:
`{prefix}_t{time}_rX.tsv`

For example, `d0_t0_r1.tsv` represents measurements from d0 cells
at time point 0 hours (t0) in biological replicate 1.

No-4sU control data:
`{prefix}_no4su.tsv`

## Analysis Workflow

### Step 1: Filter  within replicates.

Process each replicate and combine filtered files into one file:

1. Keep transcripts that have both Spl and Ret reads.
2. Keep transcripts detected across all required time points.
3. Keep only IDs that have at least one positive t0 read in each form.
4. Keep only IDs that have at least min_reads reads in each form at each timepoin (default: 30).

**Input:**
TSV files from a single biological replicate {rep}, with one file per time point:
- `{prefix}_t{time}_r{rep}.tsv`

**Output:**
A single filtered TSV file combining all time points for replicate {rep}:
- `{prefix}_r{rep}.tsv`

### Step 2: Filter across replicates.

Filter transcripts based on their presence across biological replicates:

1. Keep only transcripts that are present in at least min_rep biological replicates (default: 2).

**Input:**
Filtered TSV files from Step 1 for all biological replicates:
- `{prefix}_r{rep}.tsv`

**Output:**
A filtered TSV file for each biological replicate and a list of transcript IDs that passed the cross-replicate filter:
- `{prefix}_r{rep}_filtered.tsv`
- `{prefix}_shared_ids.txt`

### Step 3: Estimate background conversion parameters.
### Step 4: Estimate labelling efficiency.
### Step 5: Estimate RNA decay rates and half-lives.

## Development Status   b. 
This pipeline is currently under development.