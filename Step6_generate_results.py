"""Step 6: Generate diagnostic and half-life results from a Step 5 NetCDF trace."""
import argparse
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import arviz as az
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import gaussian_kde

import seaborn as sns


SPL_COLOR = "#3978B5"
RET_COLOR = "#D77B59"

def save_plot(path):
    plt.savefig(path, dpi=300, bbox_inches="tight")
    plt.close()
    print(f"Saved {path}")

def save_table(table, path, index=False):
    table.to_csv(path, index=index)
    print(f"Saved {path}")


def summarise_posterior(data, parameter, level):

    summary = az.summary(
        data.rename(parameter),
        hdi_prob=0.95,
        round_to="none",
        fmt="xarray"
    )

    summary = summary[parameter].to_dataset(dim="metric")

    summary["median"] = data.median(dim=("chain", "draw"))
    summary["draws"] = data.sizes["chain"] * data.sizes["draw"]

    summary = summary.to_dataframe().reset_index()

    if level == "transcript":
        summary["replicate"] = "Overall"

    summary["parameter"] = parameter

    return summary

def diagnostics(trace_m4, out):
    params = ["mu_log_k", "sigma_log_k", "sigma_rep"]

    summary = az.summary(
        trace_m4,
        var_names=params,
        round_to=3
    )

    save_table(summary, out / "hyperparameter_summary.csv", index=True)
    summary_all = az.summary(trace_m4, var_names=["log_k_tx"])

    print("Number of parameters:", len(summary_all))
    print("R-hat > 1.01:", (summary_all["r_hat"] > 1.01).sum())
    print("R-hat missing:", summary_all["r_hat"].isna().sum())
    print("Bulk ESS < 400:", (summary_all["ess_bulk"] < 400).sum())
    print("Tail ESS < 400:", (summary_all["ess_tail"] < 400).sum())
    save_table(summary_all, out / "convergence_summary.csv", index=True)


def hyper_trace(trace_m4, out):
    az.plot_trace(
        trace_m4,
        var_names=["mu_log_k", "sigma_log_k", "sigma_rep"],
        compact=True,
        figsize=(12, 8)
    )

    plt.tight_layout()
    save_plot(out / "hyper_trace.png")


def rep_kde(hl, tx, out):
    forms = hl.isoform.values
    reps = hl.replicate.values
    fig, axes = plt.subplots(1, 2, figsize=(10, 4), sharex=True)

    for ax, form in zip(axes, forms):
        for rep in reps:
            samples = hl.sel(
                transcript=tx, isoform=form, replicate=rep
            ).values.flatten()

            sns.kdeplot(
                samples, ax=ax,
                label=str(rep), fill=True, alpha=0.15
            )

        ax.set_title(form)
        ax.set_xlabel("log2(Half-life)")
        ax.set_ylabel("Posterior density")
        ax.legend(title="Replicate")

    fig.suptitle(f"Transcript: {tx}")
    plt.tight_layout()
    save_plot(out / "rep_kde.png")


def rep_trace(hl, tx, out):
    forms = hl.isoform.values
    reps = hl.replicate.values
    fig, axes = plt.subplots(
        len(reps), len(forms),
        figsize=(10, 2 * len(reps)),
        sharex=True, sharey=True,
        squeeze=False
    )

    for i, rep in enumerate(reps):
        for j, form in enumerate(forms):
            ax = axes[i, j]

            samples = hl.sel(
                transcript=tx, isoform=form, replicate=rep
            )

            for chain in samples.chain.values:
                ax.plot(
                    samples.draw.values,
                    samples.sel(chain=chain).values,
                    lw=0.5, alpha=0.7,
                    label=f"Chain {chain}"
                )

            ax.set_title(f"{form} - {rep}")
            ax.set_ylabel("log2(Half-life)")

            if i == len(reps) - 1:
                ax.set_xlabel("MCMC draw")

    axes[0, 0].legend()
    fig.suptitle(f"MCMC sampling: {tx}")
    plt.tight_layout()
    save_plot(out / "rep_trace.png")


def tx_kde(hl_tx, tx, out):
    forms = hl_tx.isoform.values
    fig, ax = plt.subplots(figsize=(6, 4))

    for form in forms:
        samples = hl_tx.sel(
            transcript=tx, isoform=form
        ).values.flatten()

        sns.kdeplot(
            samples, ax=ax,
            label=str(form),
            fill=True, alpha=0.2
        )

    ax.set_xlabel("log2(Half-life)")
    ax.set_ylabel("Posterior density")
    ax.set_title(f"Transcript-level estimation: {tx}")
    ax.legend()

    plt.tight_layout()
    save_plot(out / "tx_kde.png")


def tx_trace(hl_tx, tx, out):
    forms = hl_tx.isoform.values
    fig, axes = plt.subplots(1, 2, figsize=(10, 3), sharey=True)

    for ax, form in zip(axes, forms):
        samples = hl_tx.sel(transcript=tx, isoform=form)

        for chain in samples.chain.values:
            ax.plot(
                samples.draw.values,
                samples.sel(chain=chain).values,
                lw=0.5, alpha=0.7,
                label=f"Chain {chain}"
            )

        ax.set_title(form)
        ax.set_xlabel("MCMC draw")
        ax.set_ylabel("log2(Half-life)")

    axes[0].legend()
    fig.suptitle(f"Transcript-level sampling: {tx}")

    plt.tight_layout()
    save_plot(out / "tx_trace.png")


def effect_kde(hl_tx, tx, out):
    hl_diff = hl_tx.sel(isoform="Spl") - hl_tx.sel(isoform="Ret")
    samples = hl_diff.sel(transcript=tx).values.flatten()

    # Posterior statistics
    median = np.median(samples)
    hdi = az.hdi(samples, hdi_prob=0.95)
    ratio = 2 ** median
    n_samples = len(samples)

    ess = az.ess(
        hl_diff.sel(transcript=tx),
        method="bulk"
    ).to_array().item()

    # Posterior density
    x = np.linspace(min(samples.min(), 0),
                    max(samples.max(), 0), 1000)
    y = gaussian_kde(samples)(x)

    spl_color = "#3978B5"
    ret_color = "#D77B59"

    fig, ax = plt.subplots(figsize=(7, 4))

    ax.plot(x, y, color="#333333", lw=1.5)

    ax.fill_between(x, y, where=x >= 0, interpolate=True,
                    color=spl_color, alpha=0.35)

    ax.fill_between(x, y, where=x <= 0, interpolate=True,
                    color=ret_color, alpha=0.35)

    # Reference and posterior median
    ax.axvline(0, color="grey", linestyle="--", lw=1)
    ax.axvline(median, color="black", lw=1.2)

    # 95% HDI
    ax.plot(hdi, [0, 0], color="black", lw=4,
            solid_capstyle="round", label="95% HDI")

    # Direction of stability
    ax.text(0.02, 0.95, "Ret more stable",
            transform=ax.transAxes, color=ret_color,
            ha="left", va="top", fontweight="bold")

    ax.text(0.98, 0.95, "Spl more stable",
            transform=ax.transAxes, color=spl_color,
            ha="right", va="top", fontweight="bold")

    # Posterior statistics
    stats_text = (
        f"Effect size = {median:.2f}\n"
        f"95% HDI = [{hdi[0]:.2f}, {hdi[1]:.2f}]\n"
        f"Spl/Ret ratio = {ratio:.2f}\n"
        f"Posterior draws = {n_samples:,}\n"
        f"Bulk ESS = {ess:,.0f}"
    )

    ax.text(0.03, 0.80, stats_text,
            transform=ax.transAxes, fontsize=10,
            ha="left", va="top")

    ax.set_title(f"Transcript: {tx}")
    ax.set_xlabel("log2(Spl / Ret half-life)")
    ax.set_ylabel("Posterior density")
    ax.set_ylim(0, y.max() * 1.6)

    sns.despine()
    plt.tight_layout()
    save_plot(out / "effect_kde.png")


def half_life_table(posterior, out):
    # Replicate-level
    k_rep = posterior["k"]
    hl_rep = np.log(2) / k_rep

    # Transcript-level
    k_tx = np.exp(posterior["log_k_tx"])
    hl_tx_hours = np.log(2) / k_tx
    summary_all = pd.concat([
        summarise_posterior(k_rep, "k", "replicate"),
        summarise_posterior(hl_rep, "half_life", "replicate"),
        summarise_posterior(k_tx, "k", "transcript"),
        summarise_posterior(hl_tx_hours, "half_life", "transcript")
    ], ignore_index=True)
    metrics = [
        "mean", "median", "sd",
        "hdi_2.5%", "hdi_97.5%",
        "ess_bulk", "ess_tail", "r_hat", "draws"
    ]

    summary_wide = summary_all.pivot(
        index="transcript",
        columns=["replicate", "isoform", "parameter"],
        values=metrics
    )

    summary_wide = summary_wide.reorder_levels(
        [1, 2, 3, 0], axis=1
    ).sort_index(axis=1)

    summary_wide.columns = [
        "_".join(map(str, col))
        for col in summary_wide.columns
    ]

    summary_wide = summary_wide.reset_index().rename(
        columns={"transcript": "Transcript_ID"}
    )
    save_table(summary_wide, out / "half_life_summary.csv")


def population_kde(hl_tx, out):
    # Posterior median log2 half-life for each transcript
    hl_median = hl_tx.median(dim=("chain", "draw"))

    spl = hl_median.sel(isoform="Spl").values
    ret = hl_median.sel(isoform="Ret").values

    spl_color = "#3978B5"
    ret_color = "#D77B59"

    fig, ax = plt.subplots(figsize=(6, 4))

    sns.kdeplot(spl, ax=ax, color=spl_color,
                fill=True, alpha=0.25, lw=1.8, label="Spl")

    sns.kdeplot(ret, ax=ax, color=ret_color,
                fill=True, alpha=0.25, lw=1.8, label="Ret")

    # Population medians
    ax.axvline(np.median(spl), color=spl_color, ls="--", lw=1.2)
    ax.axvline(np.median(ret), color=ret_color, ls="--", lw=1.2)

    ax.set_xlabel("log2(Half-life)")
    ax.set_ylabel("Density")
    ax.set_title("Distribution of transcript-level half-lives")
    ax.legend(frameon=False)

    sns.despine()
    plt.tight_layout()
    save_plot(out / "04_population_kde.png")


def population_table(hl_tx, out):
    hl_median = hl_tx.median(dim=("chain", "draw"))
    hl_population = (
        (2 ** hl_median)
        .to_dataframe(name="half_life")
        .reset_index()
    )

    population_summary = (
        hl_population.groupby("isoform")["half_life"]
        .agg(
            n_transcripts="count",
            mean="mean",
            median="median",
            sd="std",
            Q1=lambda x: x.quantile(0.25),
            Q3=lambda x: x.quantile(0.75)
        )
    )

    population_summary["IQR"] = (
        population_summary["Q3"] - population_summary["Q1"]
    )

    save_table(population_summary, out / "population_summary.csv", index=True)


def effect_population(hl_tx, out):
    from scipy.stats import gaussian_kde

    # Transcript-level posterior difference
    hl_diff = hl_tx.sel(isoform="Spl") - hl_tx.sel(isoform="Ret")
    diff_median = hl_diff.median(dim=("chain", "draw")).values

    # KDE across transcripts
    x = np.linspace(min(diff_median.min(), 0) - 0.5,
                    max(diff_median.max(), 0) + 0.5, 1000)
    if len(diff_median) < 2 or np.ptp(diff_median) == 0:
        print("Skipping effect population KDE: insufficient variation")
        return
    y = gaussian_kde(diff_median)(x)

    spl_color = "#3978B5"
    ret_color = "#D77B59"

    fig, ax = plt.subplots(figsize=(6, 4))

    ax.plot(x, y, color="#333333", lw=1.5)

    ax.fill_between(x, y, where=x >= 0, interpolate=True,
                    color=spl_color, alpha=0.35)

    ax.fill_between(x, y, where=x <= 0, interpolate=True,
                    color=ret_color, alpha=0.35)

    # Reference lines
    ax.axvline(0, color="grey", ls="--", lw=1)
    ax.axvline(np.median(diff_median), color="black", lw=1.2,
               label=f"Median = {np.median(diff_median):.2f}")

    # Direction annotations
    ax.text(0.02, 0.95, "Ret more stable",
            transform=ax.transAxes, color=ret_color,
            ha="left", va="top", fontweight="bold")

    ax.text(0.98, 0.95, "Spl more stable",
            transform=ax.transAxes, color=spl_color,
            ha="right", va="top", fontweight="bold")

    ax.set_xlabel("log2(Spl / Ret half-life)")
    ax.set_ylabel("Density")
    ax.set_title("Distribution of isoform stability differences")
    ax.set_ylim(0, y.max() * 1.3)
    ax.legend(frameon=False, loc="upper center",
              bbox_to_anchor=(0.5, 0.87))

    sns.despine()
    plt.tight_layout()
    save_plot(out / "05_effect_population.png")


def effect_population_table(hl_tx, out):
    hl_diff = hl_tx.sel(isoform="Spl") - hl_tx.sel(isoform="Ret")
    diff_median = hl_diff.median(dim=("chain", "draw")).values
    diff_population_summary = pd.Series({
        "Number of transcripts": len(diff_median),
        "Mean effect size": np.mean(diff_median),
        "Median effect size": np.median(diff_median),
        "SD": np.std(diff_median, ddof=1),
        "Q1": np.quantile(diff_median, 0.25),
        "Q3": np.quantile(diff_median, 0.75),
        "Median Spl/Ret ratio": 2 ** np.median(diff_median),
        "Spl > Ret (%)": np.mean(diff_median > 0) * 100,
        "Ret > Spl (%)": np.mean(diff_median < 0) * 100
    })

    save_table(diff_population_summary.rename("value"), out / "effect_population_summary.csv", index=True)


def make_diff_summary(hl_tx):
    hl_diff = hl_tx.sel(isoform="Spl") - hl_tx.sel(isoform="Ret")

    diff_summary = az.summary(
        hl_diff.rename("hl_diff"),
        hdi_prob=0.95,
        fmt="xarray",
        round_to="none"
    )["hl_diff"].to_dataset(dim="metric")

    diff_summary["median"] = hl_diff.median(dim=("chain", "draw"))
    diff_summary["ratio"] = 2 ** diff_summary["median"]

    diff_summary = diff_summary.to_dataframe().reset_index()

    diff_summary["draws"] = hl_diff.sizes["chain"] * hl_diff.sizes["draw"]
    # Classify transcripts based on 95% HDI
    diff_summary["stability"] = np.select(
        [
            diff_summary["hdi_2.5%"] > 0,
            diff_summary["hdi_97.5%"] < 0
        ],
        [
            "Spl more stable",
            "Ret more stable"
        ],
        default="Uncertain difference"
    )


    return diff_summary


def stability(diff_summary, out):
    categories = [
        "Spl more stable",
        "Ret more stable",
        "Uncertain difference"
    ]

    stability_summary = (
        diff_summary["stability"]
        .value_counts()
        .reindex(categories, fill_value=0)
        .to_frame("n_transcripts")
    )

    stability_summary["percentage"] = (
        stability_summary["n_transcripts"]
        / stability_summary["n_transcripts"].sum() * 100
    )

    save_table(stability_summary, out / "01_stability_summary.csv", index=True)
    colors = ["#3978B5", "#D77B59", "#B0B0B0"]

    fig, ax = plt.subplots(figsize=(6, 3))

    bars = ax.barh(
        stability_summary.index,
        stability_summary["percentage"],
        color=colors,
        height=0.55,
        alpha=0.85
    )

    for bar, (_, row) in zip(bars, stability_summary.iterrows()):
        ax.text(
            bar.get_width() + 1,
            bar.get_y() + bar.get_height() / 2,
            f'{int(row["n_transcripts"]):,} ({row["percentage"]:.1f}%)',
            va="center", fontsize=10
        )

    ax.invert_yaxis()
    ax.set_xlim(0, stability_summary["percentage"].max() * 1.35)
    ax.set_xlabel("Percentage of transcripts (%)")
    ax.set_title(
        "Classification of isoform stability\n"
        f'N = {len(diff_summary):,} transcripts',
        fontsize=12
    )

    ax.grid(axis="x", alpha=0.15)
    ax.set_axisbelow(True)

    sns.despine(left=True)
    ax.tick_params(axis="y", length=0)

    plt.tight_layout()
    save_plot(out / "01_stability.png")


def forest_spl(diff_summary, out, top_n):
    top10 = (
        diff_summary[diff_summary["hdi_2.5%"] > 0]
        .nlargest(top_n, "median")
        .sort_values("median")
    )

    if top10.empty:
        print("No qualifying transcripts for forest_spl")
        return

    fig, ax = plt.subplots(figsize=(7, 5))

    y = np.arange(len(top10))

    # 95% HDI
    ax.hlines(
        y,
        top10["hdi_2.5%"],
        top10["hdi_97.5%"],
        color="#3978B5", lw=2
    )

    # Posterior median
    ax.scatter(
        top10["median"], y,
        color="#3978B5", s=45, zorder=3
    )

    # No difference
    ax.axvline(0, color="grey", linestyle="--", lw=1)

    # Annotate half-life ratios
    for i, (_, row) in enumerate(top10.iterrows()):
        ax.annotate(
            f'{row["ratio"]:.2f}×',
            (row["hdi_97.5%"], i),
            xytext=(8, 0), textcoords="offset points",
            va="center", fontsize=9
        )

    ax.set_yticks(y)
    ax.set_yticklabels(top10["transcript"])

    ax.set_xlabel("log2(Spl / Ret half-life)")
    ax.set_ylabel("Transcript ID")
    ax.set_title(f"Top {len(top10)} transcripts with more stable Spl isoforms")

    ax.set_xlim(0, top10["hdi_97.5%"].max() * 1.25)
    ax.grid(axis="x", alpha=0.15)

    sns.despine()
    plt.tight_layout()
    save_plot(out / "02_forest_spl.png")


def forest_ret(diff_summary, out, top_n):
    # Top 10 transcripts where Ret is more stable than Spl
    top10_ret = (
        diff_summary[diff_summary["hdi_97.5%"] < 0]
        .nsmallest(top_n, "median")
        .sort_values("median", ascending=False)
        .copy()
    )

    top10_ret["ret_spl_ratio"] = 2 ** (-top10_ret["median"])

    ret_color = "#D77B59"

    if top10_ret.empty:
        print("No qualifying transcripts for forest_ret")
        return

    fig, ax = plt.subplots(figsize=(7, 5))

    y = np.arange(len(top10_ret))

    # 95% HDI
    ax.hlines(
        y,
        top10_ret["hdi_2.5%"],
        top10_ret["hdi_97.5%"],
        color=ret_color, lw=2
    )

    # Posterior median
    ax.scatter(
        top10_ret["median"], y,
        color=ret_color, s=45, zorder=3
    )

    ax.axvline(0, color="grey", linestyle="--", lw=1)

    # Ret/Spl fold difference
    for i, (_, row) in enumerate(top10_ret.iterrows()):
        ax.annotate(
            f'{row["ret_spl_ratio"]:.2f}×',
            (row["hdi_2.5%"], i),
            xytext=(-8, 0), textcoords="offset points",
            ha="right", va="center", fontsize=9
        )

    ax.set_yticks(y)
    ax.set_yticklabels(top10_ret["transcript"])

    ax.set_xlabel("log2(Spl / Ret half-life)")
    ax.set_ylabel("Transcript ID")
    ax.set_title(f"Top {len(top10_ret)} transcripts with more stable Ret isoforms")

    ax.set_xlim(top10_ret["hdi_2.5%"].min() * 1.3, 0)
    ax.grid(axis="x", alpha=0.15)

    sns.despine()
    plt.tight_layout()
    save_plot(out / "03_forest_ret.png")



def diagnostic_results(trace, out, tx=None):
    diagnostics(trace, out)
    hyper_trace(trace, out)
    if tx is not None:
        posterior = trace.posterior
        hl = (np.log(np.log(2)) - posterior["log_k"].sel(transcript=[tx])) / np.log(2)
        hl_tx = (np.log(np.log(2)) - posterior["log_k_tx"].sel(transcript=[tx])) / np.log(2)
        rep_trace(hl, tx, out)
        tx_trace(hl_tx, tx, out)


def half_life_results(posterior, out, top_n=10, tx=None):
    hl_tx = (np.log(np.log(2)) - posterior["log_k_tx"]) / np.log(2)
    diff = make_diff_summary(hl_tx)

    # Main biological result: stability classification first.
    stability(diff, out)
    forest_spl(diff, out, top_n)
    forest_ret(diff, out, top_n)
    save_table(diff, out / "effect_summary.csv")

    population_kde(hl_tx, out)
    effect_population(hl_tx, out)
    population_table(hl_tx, out)
    effect_population_table(hl_tx, out)
    half_life_table(posterior, out)

    if tx is not None:
        hl = (np.log(np.log(2)) - posterior["log_k"].sel(transcript=[tx])) / np.log(2)
        hl_single = hl_tx.sel(transcript=[tx])
        rep_kde(hl, tx, out)
        tx_kde(hl_single, tx, out)
        effect_kde(hl_single, tx, out)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prefix", required=True, help="Dataset prefix, e.g. d0")
    parser.add_argument("--input", type=Path, help="Trace file (default: {prefix}_model_trace.nc)")
    parser.add_argument("--plots", nargs="+", choices=["diagnostics", "half_life", "all"],
                        default=["all"], help="Result groups (default: all)")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--transcript", help="Exact transcript ID for optional individual plots")
    group.add_argument("--tx-index", type=int, help="Zero-based transcript index for optional individual plots")
    parser.add_argument("--top-n", type=int, default=10, help="Maximum transcripts per forest plot")
    args = parser.parse_args()
    if args.top_n < 1:
        parser.error("--top-n must be positive")

    trace_path = args.input or Path(f"{args.prefix}_model_trace.nc")
    out = Path(f"{args.prefix}_result")
    selected = {"diagnostics", "half_life"} if "all" in args.plots else set(args.plots)
    trace = az.from_netcdf(trace_path)
    posterior = trace.posterior
    tx = None
    if args.transcript is not None or args.tx_index is not None:
        ids = posterior.transcript.values
        if args.transcript is not None:
            matches = [v for v in ids if str(v) == args.transcript]
            if not matches:
                parser.error("Transcript ID not found")
            tx = matches[0]
        else:
            if not 0 <= args.tx_index < len(ids):
                parser.error("Transcript index out of range")
            tx = ids[args.tx_index]
        print("Selected transcript:", tx)

    print("Input:", trace_path)
    print("Output:", out)
    # Generate the main biological result before diagnostics when running both.
    if "half_life" in selected:
        folder = out / "half_life"
        folder.mkdir(parents=True, exist_ok=True)
        half_life_results(posterior, folder, args.top_n, tx)
    if "diagnostics" in selected:
        folder = out / "diagnostics"
        folder.mkdir(parents=True, exist_ok=True)
        diagnostic_results(trace, folder, tx)


if __name__ == "__main__":
    main()
