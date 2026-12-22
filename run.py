"""Run from the repository root with python run.py."""
import argparse
import json
import platform
from importlib.metadata import version
from pathlib import Path

from threadpoolctl import threadpool_limits

from solubility.chemistry import features, prepare
from solubility.models import PARAMS, external, internal
from solubility.sources import inputs


def run(args):
    print("1/4  Loading AqSolDB and ChEMBL", flush=True)
    aq, assay, hashes = inputs(args.data, args.offline)
    train, test, counts = prepare(aq, assay)
    print(counts, flush=True)
    print("2/4  Computing 17 base descriptors and 85 fragment counts", flush=True)
    x, xt = features(train.mol), features(test.mol)
    print("3/4  Fitting models", flush=True)
    out = args.out
    out.mkdir(parents=True, exist_ok=True)
    with threadpool_limits(limits=2):
        ext = external(train, test, x, xt)
        ext.to_csv(out / "external.csv", index=False)
        oof, audit = internal(train, x, args.new_folds)
        oof.to_csv(out / "internal.csv", index=False)
        audit.to_csv(out / "split_audit.csv", index=False)
    manifest = dict(python=platform.python_version(), packages={k: version(k) for k in
                    ["numpy", "pandas", "scikit-learn", "rdkit", "matplotlib", "scipy", "threadpoolctl"]},
                    counts=counts, sha256=hashes, features=list(x), hgb=PARAMS,
                    folds="regenerated" if args.new_folds else "reference",
                    bootstrap_draws=5000, seed=42)
    (out / "run.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    print("4/4  Evaluating paired predictions", flush=True)
    from solubility.evaluate import evaluate
    evaluate(out, oof, ext)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=Path("data"), help="Input cache")
    parser.add_argument("--out", type=Path, default=Path("results"), help="Output directory")
    parser.add_argument("--offline", action="store_true", help="Require both cached input files")
    parser.add_argument("--new-folds", action="store_true", help="Regenerate both fivefold splits")
    run(parser.parse_args())
