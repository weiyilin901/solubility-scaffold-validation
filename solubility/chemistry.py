"""Use original structures for descriptors and standardized parents for overlap checks."""
import numpy as np
import pandas as pd
from rdkit import Chem, rdBase
from rdkit.Chem import Descriptors
from rdkit.Chem.MolStandardize import rdMolStandardize
from rdkit.Chem.Scaffolds.MurckoScaffold import MurckoScaffoldSmiles

BASIC = ["MolWt", "MolLogP", "TPSA", "NumHAcceptors", "NumHDonors",
         "NumRotatableBonds", "NumAromaticRings", "RingCount"]
BASE = BASIC + ["MolMR", "HeavyAtomCount", "NumHeteroatoms", "NumValenceElectrons",
                "NumSaturatedRings", "NumAliphaticRings", "LabuteASA", "BalabanJ", "BertzCT"]
FRAGMENTS = {k: f for k, f in Descriptors.descList if k.startswith("fr_")}


def parse(smiles):
    if not isinstance(smiles, str) or "." in smiles:
        return None
    mol = Chem.MolFromSmiles(smiles)
    return mol if mol and mol.GetRingInfo().NumRings() else None


def parent_keys(mol):
    parent = rdMolStandardize.ChargeParent(mol)
    return Chem.MolToInchiKey(parent).split("-")[0], MurckoScaffoldSmiles(mol=parent)


def features(molecules):
    if len(FRAGMENTS) != 85:
        raise ValueError("Expected 85 fr_ descriptors. Check the pinned RDKit version.")
    functions = {k: getattr(Descriptors, k) for k in BASE} | FRAGMENTS
    matrix = pd.DataFrame({k: [fn(mol) for mol in molecules] for k, fn in functions.items()})
    if not np.isfinite(matrix.to_numpy()).all():
        raise ValueError("Non-finite descriptor found")
    return matrix


def prepare(aq, assay):
    counts = {"aq_raw": len(aq), "external_raw": len(assay)}
    valid = aq.InChIKey.notna() & aq.SMILES.notna() & np.isfinite(aq[["Solubility", *BASIC]]).all(axis=1)
    train = aq.loc[valid].drop_duplicates("InChIKey").copy()
    with rdBase.BlockLogs():
        train["mol"] = train.SMILES.map(parse)
        train = train.dropna(subset=["mol"]).reset_index(drop=True)
        train["scaffold"] = train.mol.map(lambda m: MurckoScaffoldSmiles(mol=m))
        train = train[train.scaffold.ne("")].reset_index(drop=True)
        train_keys = [parent_keys(m) for m in train.mol]
    # The reference study only screened parents with both identifiers available.
    usable = [(k, s) for k, s in train_keys if k and s]
    counts["unkeyed_training_parents"] = len(train_keys) - len(usable)
    keys, scaffolds = map(set, zip(*usable))
    # A metal complex may lose its ring during parent standardization.
    all_keys = {k for k, _ in train_keys if k}
    counts["all_parent_keys"] = len(all_keys)
    counts.update(train=len(train), train_scaffolds=train.scaffold.nunique(),
                  parent_keys=len(keys), parent_scaffolds=len(scaffolds))

    # Preserve assay values in micromolar until the range restriction is applied.
    s = pd.to_numeric(assay.value, errors="raise")
    test = assay.loc[s.between(0.1, 1500, inclusive="neither")].copy()
    counts["in_range"] = len(test)
    test["logS"] = np.log10(s.loc[test.index]) - 6
    with rdBase.BlockLogs():
        test["mol"] = test.canonical_smiles.map(parse)
        test = test.dropna(subset=["mol"]).copy()
        test["structure"] = test.mol.map(Chem.MolToSmiles)
        test = test.drop_duplicates("structure").copy()
        test["parent"], test["scaffold"] = zip(*(parent_keys(m) for m in test.mol))
    test = test[test.parent.ne("") & test.scaffold.ne("")]
    counts["unique_rings"] = len(test)
    test = test[~test.parent.isin(all_keys)]
    counts["novel_parent"] = len(test)
    test = test[~test.scaffold.isin(scaffolds)].reset_index(drop=True)
    if test.empty or set(test.parent) & all_keys or set(test.scaffold) & scaffolds:
        raise ValueError("External holdout failed its overlap checks")
    counts.update(external=len(test), external_scaffolds=test.scaffold.nunique(),
                  external_parents=test.parent.nunique())
    return train, test, counts
