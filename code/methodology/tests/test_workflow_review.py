"""Scientific regressions from an independent review of the new workflow."""
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch
import numpy as np
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from acetylomics.io import pair_columns, sha256
from acetylomics.stats import cindex, percentile_expression, differential
from acetylomics.models import nested_paired_classifier
from acetylomics.pipeline import load_cohort
from acetylomics.predict import predict
from acetylomics.survival import ridge_cox_holdout
from acetylomics.spatial import sparse_percentile_module
from scipy import sparse, stats


class IndependentReview(unittest.TestCase):
    def test_sparse_module_matches_dense_ranks_including_zero_ties(self):
        dense=np.array([[0,1,0],[0,2,4],[1,2,0],[3,0,0],[3,0,0]],dtype=float)
        # Include an explicit stored zero and a duplicate sparse coordinate.
        x=sparse.coo_matrix((np.r_[dense[dense!=0],0.,1.],
            (np.r_[np.nonzero(dense)[0],0,2],np.r_[np.nonzero(dense)[1],0,0])),shape=dense.shape)
        expected=stats.rankdata(x.toarray(),axis=0,method="average")[[0,2,3]].mean(axis=0)/len(dense)
        np.testing.assert_allclose(sparse_percentile_module(x,[0,2,3]),expected,atol=1e-14)

    def test_censor_at_event_time_is_comparable(self):
        # Cross-checked with R survival::concordance(reverse=TRUE): one
        # concordant later event and one discordant same-time censor => 0.5.
        self.assertEqual(cindex([1, 1, 2], [1, 0, 1], [2, 3, 1]), .5)
        with self.assertRaises(ValueError):
            cindex([1, 2], [1, 0], [float("nan"), 1])

    def test_repeated_patient_is_not_an_independent_pair(self):
        sm = pd.DataFrame({"sample_id":list("abcdef"), "group":["primary", "brain_metastasis"]*3,
                           "pair_id":["p1", "p1", "p2", "p2", "p3", "p3"],
                           "patient_id":["one", "one", "one", "one", "three", "three"]})
        with self.assertRaisesRegex(ValueError, "Multiple pairs"):
            pair_columns(sm)
        with self.assertRaisesRegex(ValueError, "independent patients"):
            differential(pd.DataFrame(np.ones((1, 6)), index=["A"], columns=sm.sample_id), sm, False)

    def test_unknown_label_cannot_become_negative(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            pd.DataFrame({"sample_id":["GSM1"], "patient_id":["one"], "group":["unknown"]}).to_csv(root/"samples.tsv", sep="\t", index=False)
            with patch("acetylomics.pipeline.read_series", return_value=(pd.DataFrame([[1]], index=["A"], columns=["GSM1"]), pd.DataFrame())):
                with self.assertRaisesRegex(ValueError, "Unexpected binary group"):
                    load_cohort(root,{"id":"toy", "matrix":"unused", "samples":"samples.tsv", "paired":False},root,root)

    def test_rank_rejects_missing_or_duplicate_identifiers(self):
        expression = pd.DataFrame({"S1":[1., float("nan")]}, index=["A", "B"])
        with self.assertRaisesRegex(ValueError, "Nonfinite"):
            percentile_expression(expression,["A", "B"])
        with self.assertRaisesRegex(ValueError, "unique genes"):
            percentile_expression(expression,["A", "A"])

    def test_probability_inference_requires_same_rank_universe(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory); universe=root/"universe.tsv"; model_path=root/"model.json"
            pd.DataFrame({"gene":["A", "B"]}).to_csv(universe, sep="\t", index=False)
            model={"genes":["A"], "means":[0.], "scales":[1.], "coefficients":[1.], "intercept":0.,
                   "threshold":.5, "rank_universe_sha256":sha256(universe)}
            model_path.write_text(json.dumps(model))
            x=pd.DataFrame({"s":[1., 2.]},index=["A", "B"])
            self.assertTrue(np.isfinite(predict(x,model_path,universe).brain_tissue_classifier_probability).all())
            pd.DataFrame({"gene":["A", "B", "C"]}).to_csv(universe, sep="\t", index=False)
            with self.assertRaisesRegex(ValueError, "differs"):
                predict(x,model_path,universe)

    def test_classifier_rejects_fractional_binary_labels(self):
        x=np.ones((6, 2)); patients=np.repeat(["a", "b", "c"], 2)
        with self.assertRaisesRegex(ValueError, "0/1"):
            nested_paired_classifier(x,[0,.5]*3,patients,x[:2],42)

    def test_survival_features_require_patient_alignment(self):
        clinical=pd.DataFrame({"patient_id":[f"p{i}" for i in range(20)],"time":np.arange(1,21),"event":1})
        features=pd.DataFrame(np.ones((20,2)),index=clinical.patient_id.iloc[::-1])
        definition=dict(endpoint="OS",time_origin="surgery",time_unit="days",event_definition="death",source="toy")
        with self.assertRaisesRegex(ValueError, "ordered by clinical patient_id"):
            ridge_cox_holdout(features,clinical,definition)


if __name__ == "__main__": unittest.main()
