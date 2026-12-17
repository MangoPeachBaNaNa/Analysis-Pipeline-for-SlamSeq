"""
Bayesian hierarchical model for RNA half-life estimation.

Inputs:
    {prefix}_rX_filtered.tsv for each replicate X
    {prefix}_eta_joint.tsv
    {prefix}_lambda_4su.txt
    background_params.txt

Output:
    {prefix}_model_trace.nc
"""

import argparse
import time
from pathlib import Path
import numpy as np
import pandas as pd
import pymc as pm
import pytensor.tensor as pt
from scipy.special import gammaln, betaln

def beta_binomial_logpmf(k, n, mu, phi):
    mu = np.clip(mu, 1e-12, 1 - 1e-12)
    alpha = mu * phi
    beta = (1 - mu) * phi
    log_choose = gammaln(n + 1) - gammaln(k + 1) - gammaln(n - k + 1)
    return log_choose + betaln(k + alpha, n - k + beta) - betaln(alpha, beta)

import csv
from collections import Counter

# CHANGED: instead of using pandas groupby, aggregate counts using Counter
def prepare_data(prefix, n_reps, eta_path):
    forms = ["Spl", "Ret"]
    reps = [f"R{r}" for r in range(1, n_reps + 1)]
    # Aggregate reads across replicates and timepoints
    counts = Counter()
    for r in range(1, n_reps + 1):
        path = f"{prefix}_r{r}_filtered.tsv"
        n_reads = 0
        with open(path, newline="") as f:
            reader = csv.DictReader(f, delimiter="\t")
            for row in reader:
                t = float(row["time"])
                if t not in (3, 12):
                    continue
                key = (row["Combined_ID"], 
                       row["Assignment"],
                       f"R{r}",
                       t,
                       int(row["Conversions"]),
                       int(row["Convertable"]))
                counts[key] += 1
                n_reads += 1
        print(f"R{r}: {n_reads:,} reads", flush=True)

    print(f"Total reads: {sum(counts.values()):,}")
    print(f"Aggregated rows: {len(counts):,}")

    agg_data = pd.DataFrame(((*key, count) for key, count in counts.items()),
                            columns=["Combined_ID", "Assignment", "replicate", "time", "Conversions", "Convertable", "count"])
    del counts
    # Define indices
    transcript_ids = np.sort(agg_data["Combined_ID"].unique())
    agg_data["tx_idx"] = pd.Categorical(agg_data["Combined_ID"], categories=transcript_ids).codes
    agg_data["form_idx"] = pd.Categorical(agg_data["Assignment"], categories=forms).codes
    agg_data["rep_idx"] = pd.Categorical(agg_data["replicate"], categories=reps).codes
    
    # Read estimated eta
    eta_lookup = pd.read_csv(eta_path, sep="\t").set_index(["Combined_ID", "Assignment"])["eta_hat"]
    agg_data["eta"] = eta_lookup.reindex(pd.MultiIndex.from_frame(agg_data[["Combined_ID", "Assignment"]])).to_numpy(dtype=float)
    eta = agg_data["eta"].to_numpy()

    # Remove columns no longer needed
    agg_data.drop(columns=["Combined_ID", "Assignment", "replicate"], inplace=True)
    coords = {"transcript": transcript_ids,"isoform": forms, "replicate": reps}
    return agg_data, coords


def prepare_likelihood(agg_data, forms, bg_path, lambda_path):
    bg_params = pd.read_csv(bg_path, sep="\t").set_index("Assignment")

    with open(lambda_path) as f:
        lambda_4su = float(f.read().strip())

    mu0 = bg_params.loc[forms, "mu"].to_numpy()
    phi = bg_params.loc[forms, "phi"].to_numpy()

    form_idx = agg_data["form_idx"].to_numpy(dtype="int32")

    K = agg_data["Conversions"].to_numpy(dtype="int32")
    N = agg_data["Convertable"].to_numpy(dtype="int32")

    m0 = mu0[form_idx]
    ph = phi[form_idx]

    m1 = 1 - (1 - m0) * (1 - lambda_4su)
    log_f0 = betabinom.logpmf(K, N, m0 * ph, (1 - m0) * ph)
    log_f1 = betabinom.logpmf(K, N, m1 * ph, (1 - m1) * ph)

    d = np.expm1(log_f1 - log_f0)
    return d


def fit_bayesian_model(agg_data, coords, d,
                       draws=500, tune=200, chains=2,
                       cores=2, target_accept=0.9, seed=42):

    tx_idx = agg_data["tx_idx"].to_numpy(dtype="int32")
    form_idx = agg_data["form_idx"].to_numpy(dtype="int32")
    rep_idx = agg_data["rep_idx"].to_numpy(dtype="int32")

    t = agg_data["time"].to_numpy(dtype=float)
    eta = agg_data["eta"].to_numpy(dtype=float)
    count = agg_data["count"].to_numpy(dtype="int64")

    with pm.Model(coords=coords) as m4_model:

        # Population level
        mu_log_k = pm.Normal("mu_log_k", mu=np.log(0.2), sigma=1.5, dims="isoform")
        sigma_log_k = pm.HalfNormal("sigma_log_k", sigma=1, dims="isoform")

        # Transcript level
        z_tx = pm.Normal("z_tx", 0, 1, dims=("transcript", "isoform"))
        log_k_tx = pm.Deterministic("log_k_tx", mu_log_k + sigma_log_k * z_tx, dims=("transcript", "isoform"))

        # Replicate level
        sigma_rep = pm.HalfNormal("sigma_rep", sigma=0.5, dims="isoform")
        z_rep = pm.Normal("z_rep", 0, 1, dims=("transcript", "isoform", "replicate"))
        log_k = pm.Deterministic("log_k", log_k_tx[:, :, None] + sigma_rep[None, :, None] * z_rep, dims=("transcript", "isoform", "replicate"))
        k = pm.Deterministic("k", pt.exp(log_k), dims=("transcript", "isoform", "replicate"))

        # Labelled RNA fraction
        pi = eta * pt.exp(-k[tx_idx, form_idx, rep_idx] * t)

        # Aggregated likelihood
        pm.Potential("likelihood", pt.sum(count * pt.log1p(pi * d)))

        # Replicate-level half-life
        half_life = pm.Deterministic("half_life", np.log(2) / k, dims=("transcript", "isoform", "replicate"))

        # Transcript-level half-life
        half_life_tx = pm.Deterministic("half_life_tx", np.log(2) / pt.exp(log_k_tx), dims=("transcript", "isoform"))

        # MCMC sampling
        trace = pm.sample(draws=draws,
                          tune=tune,
                          chains=chains,
                          cores=cores,
                          target_accept=target_accept,
                          random_seed=seed)
    return trace


def main():
    start_time = time.perf_counter()
    parser = argparse.ArgumentParser(description="Bayesian hierarchical model for RNA half-life estimation.")

    parser.add_argument("--prefix", required=True)
    parser.add_argument("--n_reps", type=int, default=4)
    parser.add_argument("--bg_params", required=True)
    parser.add_argument("--eta", default=None)
    parser.add_argument("--lambda_4su", default=None)

    parser.add_argument("--draws", type=int, default=500)
    parser.add_argument("--tune", type=int, default=200)
    parser.add_argument("--chains", type=int, default=2)
    parser.add_argument("--cores", type=int, default=2)
    parser.add_argument("--target_accept", type=float, default=0.9)
    parser.add_argument("--seed", type=int, default=42)

    parser.add_argument("--output", default=None)

    args = parser.parse_args()

    prefix = args.prefix

    eta_path = args.eta or f"{prefix}_eta_joint.tsv"
    lambda_path = args.lambda_4su or f"{prefix}_lambda_4su.txt"
    output = args.output or f"{prefix}_model_trace.nc"

    # Prepare experimental data
    agg_data, coords = prepare_data(prefix, args.n_reps, eta_path)

    # Precompute likelihood ratios
    d = prepare_likelihood(agg_data, coords["isoform"], args.bg_params, lambda_path)

    # Fit Bayesian model
    trace = fit_bayesian_model(agg_data, coords, d, 
                               draws=args.draws,
                               tune=args.tune,
                               chains=args.chains,
                               cores=args.cores,
                               target_accept=args.target_accept,
                               seed=args.seed)
    
    Path(output).parent.mkdir(parents=True, exist_ok=True)
    trace.to_netcdf(output)
    print(f"Posterior samples saved to {output}")
    print(f"Total runtime: {(time.perf_counter() - start_time)/60:.2f} min")
    
if __name__ == "__main__":
    main()