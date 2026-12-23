"""
Generate plots, tables, and other outputs from the model trace file.

Input:
    {prefix}_model_trace.nc
    
Outputs:

"""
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
    save_plot(out / "forest_ret.png")



OUTPUTS = ("diagnostics", "hyper_trace", "rep_kde", "rep_trace", "tx_kde",
           "tx_trace", "effect_kde", "half_life_table", "population_kde",
           "population_table", "effect_population", "effect_population_table",
           "effect_table", "stability", "forest_spl", "forest_ret")

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, type=Path, help="Step 5 .nc trace")
    parser.add_argument("--output-dir", type=Path, default=Path("step6_results"))
    parser.add_argument("--plots", nargs="+", choices=["all", *OUTPUTS], required=True,
                        help="Select one or more outputs (including tables)")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--transcript", help="Exact transcript ID")
    group.add_argument("--tx-index", type=int, help="Zero-based transcript index")
    parser.add_argument("--top-n", type=int, default=10)
    args = parser.parse_args()
    if args.top_n < 1:
        parser.error("--top-n must be positive")
    selected = set(OUTPUTS if "all" in args.plots else args.plots)
    out = args.output_dir
    out.mkdir(parents=True, exist_ok=True)
    trace = az.from_netcdf(args.input)
    posterior = trace.posterior
    print("Posterior variables:", list(posterior.data_vars))
    tx = None
    single = {"rep_kde", "rep_trace", "tx_kde", "tx_trace", "effect_kde"}
    if selected & single:
        ids = posterior.transcript.values
        if args.transcript is not None:
            matches = [v for v in ids if str(v) == args.transcript]
            if not matches:
                parser.error("Transcript ID not found")
            tx = matches[0]
        else:
            idx = args.tx_index if args.tx_index is not None else 0
            if not 0 <= idx < len(ids):
                parser.error("Transcript index out of range")
            tx = ids[idx]
        print("Selected transcript:", tx)
    if "diagnostics" in selected: diagnostics(trace, out)
    if "hyper_trace" in selected: hyper_trace(trace, out)
    if selected & {"rep_kde", "rep_trace"}:
        hl = (np.log(np.log(2)) - posterior["log_k"].sel(transcript=[tx])) / np.log(2)
        if "rep_kde" in selected: rep_kde(hl, tx, out)
        if "rep_trace" in selected: rep_trace(hl, tx, out)
    if "half_life_table" in selected: half_life_table(posterior, out)
    tx_outputs = {"tx_kde", "tx_trace", "effect_kde", "population_kde", "population_table",
                  "effect_population", "effect_population_table", "effect_table", "stability", "forest_spl", "forest_ret"}
    if selected & tx_outputs:
        log_k = posterior["log_k_tx"]
        if not selected & (tx_outputs - single):
            log_k = log_k.sel(transcript=[tx])
        hl_tx = (np.log(np.log(2)) - log_k) / np.log(2)
        for name in ("tx_kde", "tx_trace", "effect_kde"):
            if name in selected: globals()[name](hl_tx, tx, out)
        for name in ("population_kde", "population_table", "effect_population", "effect_population_table"):
            if name in selected: globals()[name](hl_tx, out)
        if selected & {"effect_table", "stability", "forest_spl", "forest_ret"}:
            diff = make_diff_summary(hl_tx)
            if "effect_table" in selected: save_table(diff, out / "effect_summary.tsv")
            if "stability" in selected: stability(diff, out)
            if "forest_spl" in selected: forest_spl(diff, out, args.top_n)
            if "forest_ret" in selected: forest_ret(diff, out, args.top_n)

if __name__ == "__main__":
    main()
