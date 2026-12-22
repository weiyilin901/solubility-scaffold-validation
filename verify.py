"""Compare a fresh full run against the reference at the reported precision."""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REF = Path(__file__).resolve().parent / "reference"


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def verify(folder):
    run = read_json(folder / "run.json")
    counts = run["counts"]
    for key, expected in {"train": 6534, "external": 1581, "external_scaffolds": 956}.items():
        if counts[key] != expected:
            raise ValueError(f"{key} changed from {expected} to {counts[key]}")
    audit = pd.read_csv(folder / "split_audit.csv")
    if len(audit) != 10 or audit.loc[audit.split == "Scaffold", "shared"].tolist() != [0] * 5:
        raise ValueError("Invalid fold audit")
    def scores(base):
        return pd.read_csv(base / "metrics.csv").set_index(["split", "model"]).sort_index()
    pd.testing.assert_frame_equal(scores(folder).round(3), scores(REF).round(3))
    actual, expected = [read_json(p / "comparison.json") for p in (folder, REF)]
    for metric in ["RMSE", "MAE"]:
        for item in ["delta", "ci95"]:
            np.testing.assert_array_equal(np.round(actual[metric][item], 3),
                                          np.round(expected[metric][item], 3))
    print("PASS: counts, fold overlap, metrics and intervals match at three decimals.")


if __name__ == "__main__":
    verify(Path(sys.argv[1]) if len(sys.argv) > 1 else Path("results"))
