"""Matched folds across feature sets and independent external predictions."""
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.base import clone
from sklearn.dummy import DummyRegressor
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.linear_model import Ridge
from sklearn.model_selection import GroupKFold, KFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

from .chemistry import BASE, BASIC

REFERENCE = Path(__file__).resolve().parents[1] / "reference"
PARAMS = dict(loss="squared_error", learning_rate=0.1, max_iter=150, max_leaf_nodes=31,
              min_samples_leaf=20, max_bins=255, early_stopping=False, random_state=42)


def split_labels(train, regenerate=False):
    if not regenerate:
        table = pd.read_csv(REFERENCE / "folds.csv").set_index("ID", verify_integrity=True)
        if not train.ID.is_unique or set(table.index) != set(train.ID):
            raise ValueError("AqSolDB IDs differ from the reference folds")
        return table.loc[train.ID, ["Random_fold", "Scaffold_fold"]].reset_index(drop=True)
    labels = pd.DataFrame(index=train.index)
    splits = {"Random": KFold(5, shuffle=True, random_state=42).split(train),
              "Scaffold": GroupKFold(5).split(train, groups=train.scaffold.to_numpy())}
    for name, iterator in splits.items():
        for i, (_, held) in enumerate(iterator, 1):
            labels.loc[held, name + "_fold"] = i
    return labels.astype(int)


def internal(train, x, regenerate=False):
    folds = split_labels(train, regenerate)
    initial = pd.concat([train[BASE], x.iloc[:, 17:]], axis=1)
    tree = HistGradientBoostingRegressor(**PARAMS)
    choices = {
        "mean": (DummyRegressor(), train[BASIC]),
        "ridge8": (make_pipeline(StandardScaler(), Ridge(alpha=1)), train[BASIC]),
        "hgb8": (tree, train[BASIC]), "hgb17": (tree, train[BASE]),
        "hgb102": (tree, initial), "rdkit17": (tree, x[BASE]), "rdkit102": (tree, x)
    }
    out = train[["ID", "Solubility", "scaffold"]].copy()
    audit = []
    for split in ["Random", "Scaffold"]:
        col = split + "_fold"
        out[col] = folds[col]
        if set(out[col]) != set(range(1, 6)):
            raise ValueError("Expected exactly five folds")
        for i in range(1, 6):
            held = out[col].eq(i)
            seen = out.loc[held, "scaffold"].isin(out.loc[~held, "scaffold"])
            if split == "Scaffold" and seen.any():
                raise ValueError("Scaffold leakage in validation")
            audit.append(dict(split=split, fold=i, train=(~held).sum(), test=held.sum(),
                              shared=out.loc[held, "scaffold"][seen].nunique(), seen_fraction=seen.mean()))
            for name, (estimator, matrix) in choices.items():
                model = clone(estimator).fit(matrix.loc[~held], out.loc[~held, "Solubility"])
                out.loc[held, split + "_" + name] = model.predict(matrix.loc[held])
            print(f"{split} fold {i}/5 complete", flush=True)
    return out, pd.DataFrame(audit)


def external(train, test, x, xt):
    if not x.columns.equals(xt.columns):
        raise ValueError("Feature names or order differ across datasets")
    out = test[["molecule_chembl_id", "scaffold", "logS"]].copy()
    out["mean"] = train.Solubility.mean()
    for n in (17, 102):
        model = HistGradientBoostingRegressor(**PARAMS)
        model.fit(x.iloc[:, :n], train.Solubility)
        out[f"pred_{n}"] = model.predict(xt.iloc[:, :n])
    return out
