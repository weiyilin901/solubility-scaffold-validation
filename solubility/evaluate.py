"""Metrics on pooled predictions and paired resampling of external scaffolds."""
import json

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.metrics import mean_absolute_error, r2_score, root_mean_squared_error


def metrics(y, pred):
    return dict(RMSE=root_mean_squared_error(y, pred), MAE=mean_absolute_error(y, pred),
                bias=np.mean(pred - y), R2=r2_score(y, pred),
                Spearman=spearmanr(y, pred).statistic if np.ptp(pred) else np.nan)


def bootstrap(ext, draws=5000, seed=42):
    """Resample whole scaffolds and retain multiplicities in both predictions."""
    err = pd.DataFrame({"scaffold": ext.scaffold, "n": 1})
    for n in (17, 102):
        residual = ext[f"pred_{n}"] - ext.logS
        err[f"sq{n}"] = residual ** 2
        err[f"abs{n}"] = residual.abs()
    groups = err.groupby("scaffold", sort=True).sum().to_numpy()
    rng = np.random.default_rng(seed)
    deltas = []
    for _ in range(draws):
        indices = rng.integers(0, len(groups), size=len(groups))
        count, a, b, c, d = groups[indices].sum(axis=0)
        deltas.append([np.sqrt(c / count) - np.sqrt(a / count), (d - b) / count])
    return pd.DataFrame(deltas, columns=["RMSE", "MAE"])


def evaluate(out, oof, ext):
    rows = []
    for split in ("Random", "Scaffold"):
        for model in ("mean", "ridge8", "hgb8", "hgb17", "hgb102", "rdkit17", "rdkit102"):
            rows.append(dict(split=split, model=model,
                             **metrics(oof.Solubility, oof[f"{split}_{model}"])))
    for name, key in [("mean", "mean"), ("rdkit17", "pred_17"), ("rdkit102", "pred_102")]:
        rows.append(dict(split="External", model=name, **metrics(ext.logS, ext[key])))
    scores = pd.DataFrame(rows)
    scores.to_csv(out / "metrics.csv", index=False)
    print(scores.round(4).to_string(index=False))
    external = scores[scores.split.eq("External")].set_index("model")
    draws = bootstrap(ext)
    summary = {}
    for m in ["RMSE", "MAE"]:
        delta = external.loc["rdkit102", m] - external.loc["rdkit17", m]
        summary[m] = dict(delta=delta, ci95=draws[m].quantile([.025, .975]).tolist())
    print(json.dumps(summary, indent=2))
    (out / "comparison.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    draws.to_csv(out / "bootstrap.csv", index=False)
    bins = pd.cut(ext.logS, [-np.inf, -6, -5, -4, -3, -2, np.inf], right=False)
    profile = []
    for interval, group in ext.groupby(bins, observed=True):
        row = {"interval": str(interval), "count": len(group)}
        for n in [17, 102]:
            residual = group[f"pred_{n}"] - group.logS
            row[f"MAE_{n}"] = residual.abs().mean()
            row[f"bias_{n}"] = residual.mean()
        row["delta_MAE"] = row["MAE_102"] - row["MAE_17"]
        profile.append(row)
    pd.DataFrame(profile).to_csv(out / "error_by_logS.csv", index=False)
    from .plots import plot_results
    plot_results(out, oof, ext, draws, summary)
