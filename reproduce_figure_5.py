"""Reproduce Figure 5 from a seeded negative-binomial simulation."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import numpy as np
import pandas as pd
from scipy.stats import kendalltau, rankdata

SEED = 20261210
N_GENES = 2000
N_DE = 200
N_SELECTED = 300
N_REPS = 10
DISPERSION = 0.15
METHODS = ("Raw logFC", "Median-of-ratios", "Gamma")
COLORS = ("#D55E00", "#00856A", "#0072B2")
MARKERS = ("o", "s", "^")
SCENARIOS = {
    "Global RNA shift": [0., 0.1, 0.3, 0.5, 1.0],
    "Compositional imbalance": [0.1, 0.3, 0.5, 0.7],
    "Housekeeping perturbation": [1., 1.5, 2., 3., 5.],
    "Sample-size imbalance": [(3, 3), (3, 10), (10, 3), (3, 20), (20, 3), (10, 10)],
    "One-sided DE": ["All down", "All up"],
}
X_LABELS = ("Global shift (log₂)", "Upregulated fraction", "Housekeeping multiplier",
            "Libraries in A:B", "Direction of DE")


def sample_counts(rng, baseline, effects, n_a, n_b):
    """Use a negative-binomial mean with independent log-normal library factors."""
    relative_depth = np.exp(rng.normal(0., 0.25, n_a + n_b) - 0.25**2 / 2)
    mean = baseline[:, None] * relative_depth
    mean[:, :n_a] *= np.exp2(effects[:, None])
    size = 1 / DISPERSION
    return rng.negative_binomial(size, size / (size + mean))


def statistics(counts, n_a):
    z = np.log1p(counts)
    raw = z[:, :n_a].mean(axis=1) - z[:, n_a:].mean(axis=1)
    factors = np.exp(np.median(z - z.mean(axis=1, keepdims=True), axis=0))
    normal = np.log1p(counts / factors)
    mor = normal[:, :n_a].mean(axis=1) - normal[:, n_a:].mean(axis=1)
    return (raw, mor, raw - np.median(raw))


def simulate():
    jobs = [(s, level) for s, levels in SCENARIOS.items() for level in levels]
    baseline_seed, *job_seeds = np.random.SeedSequence(SEED).spawn(1 + len(jobs))
    rng = np.random.default_rng(baseline_seed)
    baseline = np.exp(rng.normal(np.log(100), 1., N_GENES))
    de_genes = rng.permutation(N_GENES)[:N_DE]
    magnitude = rng.uniform(0.5, 2., N_DE)
    pilot = sample_counts(rng, baseline, np.zeros(N_GENES), 10, 10)
    pilot_sd = np.log1p(pilot).std(axis=1, ddof=1)
    selected = np.argsort(-pilot_sd, kind="stable")[:N_SELECTED]
    candidate = np.flatnonzero((baseline >= 20) & ~np.isin(np.arange(N_GENES), de_genes))
    housekeeping = candidate[np.argsort(pilot_sd[candidate], kind="stable")[:100]]
    results = []
    for (scenario, level), job_seed in zip(jobs, job_seeds):
        n_a, n_b = level if scenario == "Sample-size imbalance" else (10, 10)
        fraction = level if scenario == "Compositional imbalance" else 0.5
        if scenario == "One-sided DE":
            fraction = float(level == "All up")
        n_up = int(round(fraction * N_DE))
        effects = np.zeros(N_GENES)
        effects[de_genes] = np.r_[magnitude[:n_up], -magnitude[n_up:]]
        true_de = effects[de_genes].copy()
        if scenario == "Global RNA shift":
            effects += level
        if scenario == "Housekeeping perturbation":
            effects[housekeeping] += np.log2(level)
        xtext = ":".join(map(str, level)) if isinstance(level, tuple) else str(level)
        ranks = np.zeros((len(METHODS), N_REPS, N_SELECTED))
        tau = np.zeros((len(METHODS), N_REPS))
        direction = tau.copy()
        for j, rep_seed in enumerate(job_seed.spawn(N_REPS)):
            counts = sample_counts(np.random.default_rng(rep_seed), baseline, effects, n_a, n_b)
            for m, stat in enumerate(statistics(counts, n_a)):
                ranks[m, j] = rankdata(-np.abs(stat[selected]), method="average")
                tau[m, j] = kendalltau(np.abs(effects[selected]), np.abs(stat[selected])).statistic
                direction[m, j] = np.mean(np.sign(stat[de_genes]) == np.sign(true_de))
        assert np.isfinite(tau).all()
        for m, method in enumerate(METHODS):
            results.append(dict(scenario=scenario, setting=xtext, method=method, n_A=n_a, n_B=n_b,
                                replicates=N_REPS, selected_genes=N_SELECTED,
                                SSS=ranks[m].std(axis=0, ddof=1).mean(),
                                Kendall_tau_b_mean=tau[m].mean(), Kendall_tau_b_SD=tau[m].std(ddof=1),
                                direction_accuracy_mean=direction[m].mean(),
                                direction_accuracy_SD=direction[m].std(ddof=1)))
    return pd.DataFrame(results)


def curves(ax, subset, column, labels, error=None):
    for method, color, marker in zip(METHODS, COLORS, MARKERS):
        series = subset.loc[subset.method == method]
        y = series[column]
        ax.errorbar(np.arange(len(series)), y, yerr=series[error] if error else None,
                    color=color, marker=marker, label=method.replace("Gamma", "Γ"),
                    linewidth=1.3, markersize=4.3, capsize=2)
    ax.set_xticks(np.arange(len(labels)), labels)
    ax.grid(axis="y", linewidth=0.5, alpha=0.25)
    ax.set_axisbelow(True)


def render_all(out, frame):
    plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
                         "pdf.fonttype": 42, "savefig.facecolor": "white"})
    fig, axes = plt.subplots(2, 3, figsize=(9.1, 5.3), layout="constrained")
    y_min = np.floor(frame.SSS.min() / 2) * 2
    y_max = np.ceil(frame.SSS.max() / 2) * 2
    for i, (scenario, _) in enumerate(SCENARIOS.items()):
        ax = axes.flat[i]
        data = frame.loc[frame.scenario == scenario]
        curves(ax, data, "SSS", data.setting.unique())
        ax.set(ylim=(y_min, y_max), xlabel=X_LABELS[i], ylabel="SSS (rank positions)")
        ax.set_title(f"{'ABCDE'[i]}  {scenario}", loc="left", weight="bold")
        if i == 0:
            ax.legend(loc="upper left", frameon=False, fontsize=7)
    ax = axes.flat[5]
    values = (frame.groupby(["scenario", "method"]).SSS.mean().unstack()
              .reindex(index=list(SCENARIOS), columns=METHODS)).to_numpy()
    im = ax.imshow(values, vmin=y_min, vmax=y_max, cmap="Blues", aspect="auto")
    ax.set_title("F  Mean across settings", loc="left", weight="bold")
    ax.set_xticks(range(3), ["Raw", "Ratios", "Γ"])
    ax.set_yticks(range(5), ["Global", "Composition", "Housekeeping", "Sample size", "One-sided"])
    for i, j in np.ndindex(values.shape):
        ax.text(j,i,f"{values[i,j]:.1f}",ha="center",va="center",
                color="white" if (values[i,j]-y_min)/(y_max-y_min)>.62 else "black",fontsize=8)
    fig.colorbar(im, ax=ax, shrink=0.85, label="Mean SSS")
    fig.savefig(out/"Figure_5_REVISED.png", dpi=440)
    fig.savefig(out/"Figure_5_REVISED.pdf")
    plt.close(fig)

    def auxiliary(number, scenario, xlabel, column, error, y_label, percent=False):
        sub=frame.loc[frame.scenario == scenario]
        fig, ax = plt.subplots(figsize=(6.1, 2.55), layout="constrained")
        curves(ax, sub, column, sub.setting.unique(), error=error)
        ax.set(xlabel=xlabel,ylabel=y_label)
        if percent:
            ax.yaxis.set_major_formatter(PercentFormatter(1))
        ax.legend(frameon=False, ncol=3, fontsize=8)
        fig.savefig(out/f"Supplementary_Figure_{number}.png", dpi=300)
        plt.close(fig)

    auxiliary(6, "Global RNA shift", X_LABELS[0], "Kendall_tau_b_mean", "Kendall_tau_b_SD", "Kendall τ-b")
    auxiliary(7, "Compositional imbalance", X_LABELS[1], "Kendall_tau_b_mean", "Kendall_tau_b_SD", "Kendall τ-b")
    auxiliary(8, "Housekeeping perturbation", X_LABELS[2], "direction_accuracy_mean", "direction_accuracy_SD", "Direction agreement", True)
    auxiliary(9, "One-sided DE", X_LABELS[4], "direction_accuracy_mean", "direction_accuracy_SD", "Direction agreement", True)


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    args=parser.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    data=simulate()
    data.to_csv(args.out/"Supplementary_Table_5.csv",index=False,float_format="%.12g")
    render_all(args.out,data)
    print(data.pivot(index=["scenario","setting"],columns="method",values="SSS").round(2).to_string())

