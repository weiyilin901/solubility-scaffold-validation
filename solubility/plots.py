"""Figures rebuilt exclusively from the current predictions."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

BLUE, TEAL, INK = "#355B9B", "#007A70", "#193446"


def plot_results(out, oof, ext, draws, summary):
    plt.rcParams.update({"axes.spines.top": False, "axes.spines.right": False,
                         "text.color": INK, "axes.labelcolor": INK, "axes.edgecolor": "#ABBAC4",
                         "axes.titleweight": "bold", "font.size": 10, "axes.axisbelow": True})
    fig, axes = plt.subplots(1, 3, figsize=(12, 4.3), layout="constrained")
    for ax, n, color in zip(axes, [17, 102], [BLUE, TEAL]):
        y, pred = ext.logS, ext[f"pred_{n}"]
        ax.scatter(y, pred, s=10, lw=0, alpha=.35, color=color)
        ax.plot([-8.5, -1], [-8.5, -1], ls="--", color=INK, lw=1)
        ax.set(xlabel="Measured logS", ylabel="Predicted logS", aspect="equal")
        ax.set_title(f"HGB-{n}    RMSE {np.sqrt(((y-pred)**2).mean()):.3f}", loc="left")
        ax.grid(color="#e6edef")
    ax = axes[2]
    ax.set_box_aspect(1)
    lo, hi = summary["RMSE"]["ci95"]
    ax.hist(draws.RMSE, bins=43, color="#76bdb5", edgecolor="white", linewidth=.5)
    ax.axvline(0, ls="--", lw=1, color=INK)
    ax.axvline(summary["RMSE"]["delta"], color=TEAL)
    ax.set(xlabel="ΔRMSE  (102 minus 17)", ylabel="Bootstrap draws")
    ax.set_title(f"95% CI  [{lo:.3f}, {hi:.3f}]", loc="left")
    fig.savefig(out / "external.png", dpi=190)
    plt.close(fig)

    fig, (left, right) = plt.subplots(1, 2, figsize=(10, 3.8), layout="constrained")
    left.hist(oof.Solubility, bins=np.arange(-14, 3, .45), color=TEAL, edgecolor="white")
    left.set(xlabel="Measured logS", ylabel="Molecules", title="AqSolDB development set")
    bins = pd.cut(oof.Solubility, [-np.inf, -6, -4, -2, 0, np.inf], right=False)
    for split, shift, color in [("Random", -.19, BLUE), ("Scaffold", .19, TEAL)]:
        errors = oof[split + "_hgb8"] - oof.Solubility
        means = errors.groupby(bins, observed=False).mean()
        right.bar(np.arange(5) + shift, means, .36, color=color, label=split)
    right.set(xticks=range(5), xticklabels=["< −6", "[−6, −4)", "[−4, −2)", "[−2, 0)", "≥ 0"],
              xlabel="Measured logS interval", ylabel="Mean residual", title="HGB-8 held-out errors")
    right.axhline(0, color=INK, lw=.9)
    right.legend(frameon=False)
    fig.savefig(out / "diagnostics.png", dpi=180)
    plt.close(fig)
