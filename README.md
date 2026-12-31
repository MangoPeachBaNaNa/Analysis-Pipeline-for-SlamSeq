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
`{prefix}_t{time}_r{rep}.tsv`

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

**Example Usage:**
```bash
# Single replicate
python3 Step1_filter_within_reps.py --prefix CellLineXD0

# Multiple replicates
python3 Step1_filter_within_reps.py --prefix CellLineXD0 --reps 4
```
---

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

**Example Usage:**
```bash
# Automatically detect replicates:
python3 Step2_filter_across_reps.py --prefix CellLineXD0

# Or manually specify replicates:
python3 Step2_filter_across_reps.py --inputs CellLineXD0_r1.tsv CellLineXD0_r2.tsv

```
---

### Step 3: Estimate background conversion parameters.
Estimate background T>C conversion rates using the no-4sU control data:
1. Keep only transcripts that passed the cross-replicate filter in Step 2.
2. Separate reads by isoform (Spl and Ret).
3. Fit a beta-binomial distribution independently for each isoform.

**Input:**
A TSV file containing reads from the no-4sU control and the list of transcript IDs generated in Step 2:
- `{prefix}_no4sU.tsv`
- `{prefix}_shared_ids.txt`

**Output:**
A parameter file containing the estimated background conversion parameters for each isoform:
- `background_params.txt`

**Example Usage:**
```bash
python3 Step3_estimate_background.py \
    --input CellLineXD0_no4sU.tsv \
    --shared-ids CellLineXD0_shared_ids.txt \
    --output background_params.txt
```

---
### Step 4: Estimate labelling efficiency.
Estimate transcript-specific labelling efficiency (\(\eta\)) and the shared 4sU-induced conversion probability (\(\lambda_{4sU}\)) using pooled t0 reads across biological replicates:

1. Pool t0 reads from all filtered biological replicates.
2. Construct a two-component beta-binomial mixture model using the background parameters estimated in Step 3.
3. Estimate labelling efficiency (\(\eta\)) for each transcript and isoform given a fixed \(\lambda_{4sU}\).
4. Optimise the shared \(\lambda_{4sU}\) by maximising the joint profile likelihood across all transcripts and isoforms.
5. Obtain the final estimates of \(\eta\) using the optimised \(\lambda_{4sU}\).

**Input:**
Filtered TSV files from Step 2 and background parameters from Step 3:
- `{prefix}_r{rep}_filtered.tsv`
- `background_params.txt`

**Output:**
- `{prefix}_lambda_4su.txt`
- `{prefix}_eta_joint.tsv`
- `{prefix}_lambda_history.tsv`
- `{prefix}_lambda_optimisation.png`

**Example Usage:**
```bash
python3 Step4_estimate_eta.py \
    --prefix CellLineXD0 \
    --n_reps 4 \
    --bg_params background_params.txt
```
---

### Step 5: Estimate RNA decay rates and half-lives.
Estimate transcript- and isoform-specific RNA decay rates (\(k\)) while accounting for biological variability across replicates:
1. Extract reads from post-labelling time points (e.g., 3h, 12h).
2. Aggregate reads with identical conversion characteristics to reduce computational cost.
3. Construct a two-component beta-binomial mixture likelihood using the background parameters from Step 3 and the labelling parameters from Step 4.
4. Fit a hierarchical Bayesian model to estimate decay rates at both transcript and replicate levels, allowing information sharing across transcripts and biological replicates.
5. Perform posterior sampling using MCMC

**Input:**
Filtered TSV files from Step 2, background parameters from Step 3, and labelling parameters from Step 4:
- `{prefix}_r{rep}_filtered.tsv`
- `background_params.txt`
- `{prefix}_lambda_4sU.txt`
- `{prefix}_eta_joint.tsv`

**Output:**
- `{prefix}_model_trace.nc`

**Example Usage:**
```bash
python3 Step5_bayesian_model.py \
    --prefix CellLineXD0 \
    --n_reps 4 \
    --bg_param background_params.txt \
    --draws 1000 \
    --tune 200 \
    --chains 2 \
    --cores 2
```
---

### Step 6: Generate result tables and plots. 
Summarise posterior estimates, evaluate model performance and compare RNA stability between Spl and Ret isoforms.

The step is divided into two main categories:

1. Model diagnostics:
2. Half-life analysis:

**Input:**
- `{prefix}_model_trace.nc`

**Output:**
A results directory containing summary tables and plots:
- `{prefix}_result/`

**Example Usage:**
```bash
python3 Step6_generate_results.py \
    --prefix CellLineXD0 \
    --plots all
```
> [!NOTE]
> Use `--help` for detailed usage instructions and available command-line arguments for each step.

## Test Run On Simulated Data

### Data simulation:
Simulated data are used to validate the analysis pipeline and evaluate its performance against known ground-truth parameters. For details of the simulation method and workflow, refer to the README.md file in the simulated_data folder.

### Test run on simulated data:
This folder contains the results generated by applying the analysis pipeline to the simulated dataset, demonstrating the pipeline workflow and expected outputs.