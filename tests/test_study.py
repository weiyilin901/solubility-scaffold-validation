"""Small deterministic checks. No network or public datasets required."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np
import pandas as pd

from solubility import sources
from solubility.chemistry import BASE, BASIC, features, parse, prepare
from solubility.evaluate import bootstrap
from solubility.models import split_labels


class StudyTests(unittest.TestCase):
    def test_feature_order_and_amide(self):
        x = features([parse("c1ccccc1"), parse("CC(=O)Nc1ccccc1")])
        self.assertEqual(x.shape, (2, 102))
        self.assertEqual(x.columns[:17].tolist(), BASE)
        self.assertEqual(x.fr_amide.tolist(), [0, 1])
        self.assertIsNone(parse("CCC"))
        self.assertIsNone(parse("c1ccccc1.[Na+]"))

    def test_parent_scaffold_deduplication_and_units(self):
        train = pd.DataFrame({"SMILES": ["c1ccccc1"], "InChIKey": ["benzene"],
                              "Solubility": [-1.0], **{k: [0] for k in BASIC}})
        assay = pd.DataFrame({"canonical_smiles": ["c1ccccc1", "Cc1ccccc1", "C1CCCCC1",
                                                   "C1CCCCC1", "C1CC1", "C1CCC1"],
                              "value": [2, 5, 10, 10, .1, 1500]})
        _, test, audit = prepare(train, assay)
        self.assertEqual(audit["in_range"], 4)
        self.assertEqual(audit["unique_rings"], 3)
        self.assertEqual(audit["novel_parent"], 2)
        self.assertEqual(test.logS.tolist(), [-5.0])

    def test_group_split(self):
        df = pd.DataFrame({"scaffold": list("aabbccddee")})
        f = split_labels(df, regenerate=True)
        self.assertTrue(f.Scaffold_fold.groupby(df.scaffold).nunique().eq(1).all())
        self.assertEqual(f.Scaffold_fold.nunique(), 5)

    def test_resampling_whole_groups_with_multiplicity(self):
        frame = pd.DataFrame({"scaffold": ["a", "a", "b"], "logS": [0, 0, 0],
                              "pred_17": [1, 3, 0], "pred_102": [0, 0, 1]})
        result = bootstrap(frame, draws=100)
        # Each draw contains aa, ab, ba or bb at the group level.
        self.assertEqual(set(result.MAE.round(5)), {-2.0, -1.0, 1.0})
        frame["pred_102"] = frame.pred_17
        self.assertTrue(bootstrap(frame, draws=10).eq(0).all().all())

    def test_assay_units_rejected(self):
        df = pd.DataFrame([dict(assay_chembl_id=sources.ASSAY, units="nM",
                                type="Solubility", activity_id=1, relation=None)])
        with self.assertRaises(ValueError):
            sources.check_assay(df)

    def test_fetch_and_reuse_cache(self):
        rows = [dict(activity_id=i, assay_chembl_id=sources.ASSAY, molecule_chembl_id=str(i),
                     canonical_smiles="C1CC1", type="Solubility", relation=None, units="uM",
                     value="10") for i in (1, 2)]
        pages = [json.dumps(dict(activities=[row], page_meta=dict(total_count=2, next=i == 0)))
                 for i, row in enumerate(rows)]
        tiny = b"ID,Solubility\nexample,1\n"
        with TemporaryDirectory() as folder, patch.object(sources, "fetch", side_effect=[tiny, *pages]) as get, \
                patch.object(sources, "AQ_SHA", sources.hashlib.sha256(tiny).hexdigest()):
            _, assay, hashes = sources.inputs(Path(folder))
            self.assertEqual(assay.activity_id.tolist(), [1, 2])
            self.assertIn("offset=1&", get.call_args_list[-1].args[0])
            self.assertEqual(sources.inputs(Path(folder), offline=True)[2], hashes)
            self.assertEqual(get.call_count, 3)


if __name__ == "__main__":
    unittest.main()
