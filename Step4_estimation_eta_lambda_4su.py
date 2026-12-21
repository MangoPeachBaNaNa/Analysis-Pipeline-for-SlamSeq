"""
Estimate eta and lambda_4su from pooled t0 reads.
input: 
    {prefix}_rX_filtered.tsv for each replicate X
    background_params.txt
    
output:
    {prefix}_lambda_4su.txt
    {prefix}_eta_joint.tsv
    {prefix}_lambda_history.tsv
    {prefix}_lambda_optimisation.png
"""
import argparse
from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

from scipy.special import gammaln, betaln
from scipy.optimize import minimize_scalar

def read_bg_params(path):
    bg_params = pd.read_csv(path, sep="\t").set_index("Assignment").to_dict(orient="index")
    return bg_params

def beta_binomial_logpmf(k, n, mu, phi):
    mu = np.clip(mu, 1e-12, 1 - 1e-12)
    alpha = mu * phi
    beta = (1 - mu) * phi
    log_choose = gammaln(n + 1) - gammaln(k + 1) - gammaln(n - k + 1)
    return log_choose + betaln(k + alpha, n - k + beta) - betaln(alpha, beta)

def prepare_t0_data(prefix, n_reps, bg_path):
    bg_params = pd.read_csv(bg_path, sep="\t").set_index("Assignment")
    t0_list = []
    for r in range(1, n_reps + 1):
        df = pd.read_csv(f"{prefix}_r{r}_filtered.tsv", sep="\t")
        df = df[df["time"] == 0].copy()
        df["replicate"] = f"R{r}"
        print(f"R{r}: {len(df):,} t0 reads")
        t0_list.append(df)
    df = pd.concat(t0_list, ignore_index=True)
    df["mu0"] = df["Assignment"].map(bg_params["mu"])
    df["phi"] = df["Assignment"].map(bg_params["phi"])
    
    # Validate background parameters and counts
    assert df["mu0"].between(0, 1, inclusive="neither").all(), "Invalid or missing background mu"
    assert np.isfinite(df["phi"]).all(), "Missing or non-finite phi"
    assert (df["phi"] > 0).all(), "Invalid phi"
    assert (df["Conversions"] >= 0).all(), "Negative conversion counts"
    assert (df["Convertable"] >= df["Conversions"]).all(), "Conversions exceed convertible sites"
    
    df["log_f0"] = beta_binomial_logpmf(df["Conversions"].to_numpy(),
        df["Convertable"].to_numpy(),
        df["mu0"].to_numpy(),
        df["phi"].to_numpy())
    return df

def estimate_eta_for_tx(df, lambda_4su):
    N = df["Convertable"].to_numpy()
    K = df["Conversions"].to_numpy()
    mu0 = df["mu0"].to_numpy()
    phi = df["phi"].to_numpy()
    log_f0 = df["log_f0"].to_numpy()
    mu1 = 1 - (1 - mu0) * (1 - lambda_4su)
    log_f1 = beta_binomial_logpmf(K, N, mu1, phi)   
    
    def negative_log_likelihood(eta):
        log_prob = np.logaddexp(np.log1p(-eta) + log_f0,np.log(eta) + log_f1)
        return -np.sum(log_prob)
    return minimize_scalar(negative_log_likelihood,
                           bounds=(1e-8, 1 - 1e-8),
                           method="bounded",options={"xatol": 1e-8, "maxiter": 200})
    
def estimate_eta_and_lambda(t0_data, lambda_bounds=(1e-4, 0.05)):

    groups = list(t0_data.groupby(["Combined_ID", "Assignment"], sort=False))
    history = []

    def profile_likelihood(lambda_4su, return_eta=False):
        total_loglik = 0
        eta_rows = []
        for (tx, form), df in groups:
            result = estimate_eta_for_tx(df, lambda_4su)
            
            if not result.success or not np.isfinite(result.fun):
                raise RuntimeError(f"Eta optimisation failed for {tx}, {form}, " f"lambda_4su={lambda_4su}")
            
            total_loglik -= result.fun
            
            if return_eta:
                eta_rows.append({
                    "Combined_ID": tx,
                    "Assignment": form,
                    "eta_hat": result.x,
                    "n_reads": len(df),
                    "n_reps": df["replicate"].nunique(),
                    "converged": result.success})
        if return_eta:
            return pd.DataFrame(eta_rows)
        history.append({"lambda_4su": lambda_4su,
                        "log_likelihood": total_loglik})
        print(f"Evaluation {len(history)}: lambda_4su = {lambda_4su:.8f}")
        return -total_loglik

    result = minimize_scalar(profile_likelihood,
                             bounds=lambda_bounds,
                             method="bounded",
                             options={"xatol": 1e-6, "maxiter": 100})
    if not result.success:
        raise RuntimeError(result.message)

    lambda_hat = result.x
    eta_joint = profile_likelihood(lambda_hat, return_eta=True)

    history = pd.DataFrame(history)
    history["evaluation"] = np.arange(1, len(history) + 1)

    return lambda_hat, eta_joint, history

def main():
    parser = argparse.ArgumentParser(description="Estimate eta and lambda_4su from pooled t0 reads.")
    parser.add_argument("--prefix", required=True)
    parser.add_argument("--n_reps", type=int, required=True)
    parser.add_argument("--bg_params", required=True)

    args = parser.parse_args()

    prefix = args.prefix

    # Prepare pooled t0 data
    t0_data = prepare_t0_data(prefix, args.n_reps, args.bg_params)

    # Joint estimation
    lambda_hat, eta_joint, history = estimate_eta_and_lambda(t0_data)

    # Save results
    with open(f"{prefix}_lambda_4su.txt", "w") as f:
        f.write(f"{lambda_hat}\n")

    eta_joint.to_csv(f"{prefix}_eta_joint.tsv", sep="\t", index=False)
    history.to_csv(f"{prefix}_lambda_history.tsv", sep="\t", index=False)

    # Plot optimisation history
    fig, ax = plt.subplots(figsize=(6, 4))

    ax.plot(history["evaluation"], history["lambda_4su"], marker="o", markersize=4)

    ax.axhline(
        lambda_hat,
        linestyle="--",
        label=fr"$\hat{{\lambda}}_{{4sU}}$ = {lambda_hat:.4f}")

    ax.set_xlabel("Function evaluation")
    ax.set_ylabel(r"$\lambda_{4sU}$")
    ax.legend(frameon=False)
    ax.spines[["top", "right"]].set_visible(False)

    plt.tight_layout()
    fig.savefig(f"{prefix}_lambda_optimisation.png", dpi=300)
    plt.close(fig)

    print(f"\nlambda_4su_hat = {lambda_hat}")
    print(f"Transcript-isoform pairs: {len(eta_joint):,}")
    print(f"Failed eta estimates: {(~eta_joint['converged']).sum()}")

if __name__ == "__main__":
    main()