# Analysis-Pipeline-for-SlamSeq

A Python-based pipeline for estimating RNA half-lives using a hierarchical Bayesian model.

## Installation

Create and activate the Conda environment:

```bash
conda env create -f slamseq.yml
conda activate slamseq
```

## Analysis Workflow

- **Step 1:** Filter reads within each replicate.
- **Step 2:** Filter transcripts across replicates.
- **Step 3:** Estimate background conversion parameters.
- **Step 4:** Estimate labelling efficiency.
- **Step 5:** Estimate RNA decay rates and half-lives.

## Development Status

This pipeline is currently under development.