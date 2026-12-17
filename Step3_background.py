"""
Background mutation rate estimation using no4su data.

Inputs:
    {prefix}_no4su.tsv
    {prefix}_shared_ids.txt from Step2_filter_across_reps.py

Output:
    background_params.txt
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from scipy.special import gammaln, betaln
from scipy.optimize import minimize_scalar


def read_no4su(no4su_path, shared_ids_path):

    with open(shared_ids_path) as f:
        shared_ids = {line.strip() for line in f if line.strip()}

    cols = ["Combined_ID", "Assignment", "Conversions", "Convertable"]

    no4su = pd.read_csv(no4su_path, sep="\t", usecols=cols,
                       dtype={"Combined_ID": str})

    no4su_matched = no4su[no4su["Combined_ID"].isin(shared_ids)].copy()

    print(f"No4su transcripts: {no4su['Combined_ID'].nunique():,}")
    print(f"Matched transcripts: {no4su_matched['Combined_ID'].nunique():,}")
    print(f"Matched reads: {len(no4su_matched):,}")
    return no4su_matched


def beta_binomial_logpmf(k, n, mu, phi):
    mu = np.clip(mu, 1e-12, 1 - 1e-12)
    alpha = mu * phi
    beta = (1 - mu) * phi
    log_choose = gammaln(n + 1) - gammaln(k + 1) - gammaln(n - k + 1)
    return log_choose + betaln(k + alpha, n - k + beta) - betaln(alpha, beta)


def fit_constant_beta_binomial(df):

    N = df["Convertable"].to_numpy(dtype=int)
    K = df["Conversions"].to_numpy(dtype=int)
    mu = K.sum() / N.sum()

    def nll(log_phi):
        phi = np.exp(log_phi)
        ll = beta_binomial_logpmf(K, N, mu, phi)
        return -ll.sum()

    result = minimize_scalar(nll, bounds=(-5, 15), method="bounded")

    if not result.success:
        raise RuntimeError(result.message)

    return {"mu": mu, "phi": np.exp(result.x)}


def estimate_background(no4su):

    results = []

    for assignment in ["Ret", "Spl"]:

        d = no4su[no4su["Assignment"] == assignment]
        bb = fit_constant_beta_binomial(d)

        results.append({
            "Assignment": assignment,
            "mu": bb["mu"],
            "phi": bb["phi"]})

        print(f"{assignment}: mu = {bb['mu']:.8f}, phi = {bb['phi']:.4f}")
    return pd.DataFrame(results)


def main():

    parser = argparse.ArgumentParser(description="Estimate background mutation rate from no4su data.")
    parser.add_argument("--input", required=True)
    parser.add_argument("--transcripts", required=True)
    parser.add_argument("--output", default="background_params.txt")

    args = parser.parse_args()
    no4su_matched = read_no4su(args.input, args.transcripts)

    bg_params = estimate_background(no4su_matched)

    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    bg_params.to_csv(args.output, sep="\t", index=False)
    print(f"Background parameters saved to {args.output}")

if __name__ == "__main__":
    main()