"""Regression checks for errors found in the supplied analysis code."""
import unittest
import tempfile
import gzip
from pathlib import Path
import sys
import numpy as np
import pandas as pd
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"src"))
from acetylomics.io import pair_columns, read_series, read_annotation, gene_expression
from acetylomics.stats import bh, cindex, percentile_expression
from acetylomics.models import nested_paired_classifier


class StatisticalIntegrity(unittest.TestCase):
    def test_pairing_uses_identifiers_under_reordering(self):
        sm=pd.DataFrame({"sample_id":["bm2","p1","bm1","p2","p3","bm3"],
            "group":["brain_metastasis","primary","brain_metastasis","primary","primary","brain_metastasis"],
            "patient_id":["2","1","1","2","3","3"],"pair_id":["2","1","1","2","3","3"]})
        a,b=pair_columns(sm)
        self.assertEqual(a,["p1","p2","p3"]);self.assertEqual(b,["bm1","bm2","bm3"])
        with self.assertRaises(ValueError):pair_columns(sm.iloc[:-1])

    def test_ambiguous_prior_is_excluded_without_alias_guessing(self):
        from acetylomics.identifiers import active_prior
        self.assertEqual(active_prior(["SPP1","TAZ","SPP1"]),["SPP1"])
        self.assertEqual(active_prior(["WWTR1","TAFAZZIN"]),["WWTR1","TAFAZZIN"])

    def test_risk_direction_never_refitted_on_validation(self):
        t=np.array([1.,2.,3.,4.]);s=np.ones(4)
        self.assertEqual(cindex(t,s,[4,3,2,1]),1)
        self.assertEqual(cindex(t,s,[1,2,3,4]),0)
        self.assertEqual(cindex(t,s,[0,0,0,0]),.5)

    def test_bh_known_values_missing_not_in_denominator(self):
        np.testing.assert_allclose(bh([.01,.04,.03,np.nan]),[.03,.04,.04,np.nan],equal_nan=True)

    def test_rank_single_sample_invariance(self):
        x=pd.DataFrame({"a":[1,2,3],"b":[50,2,1]},index=["A","B","C"])
        np.testing.assert_allclose(percentile_expression(x,list(x.index))["a"],
                                   percentile_expression(x[["a"]],list(x.index))["a"])

    def test_geo_repeated_metadata_and_ambiguous_probe(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/"matrix.gz"
            with gzip.open(p,"wt") as f:
                f.write('!Sample_geo_accession\t"GSM1"\t"GSM2"\n!Sample_characteristics_ch1\t"pair: 1"\t"pair: 1"\n!Sample_characteristics_ch1\t"site: primary"\t"site: brain"\n!series_matrix_table_begin\n"ID_REF"\t"GSM1"\t"GSM2"\n"p1"\t5\t7\n!series_matrix_table_end\n')
            x,meta=read_series(p)
            self.assertEqual(meta.loc["GSM1","Sample_characteristics_ch1_2"],"site: primary")
            self.assertEqual(x.loc["p1","GSM2"],7)
            a=Path(d)/"annot.gz"
            with gzip.open(a,"wt") as f:
                f.write('# annotation\nID\tGene symbol\np1\tTP53\np2\tABC /// DEF\np3\t\n')
            self.assertEqual(read_annotation(a).to_dict(),{"p1":"TP53"})

    def test_nested_groups_and_frozen_inference(self):
        rng=np.random.default_rng(9);groups=np.repeat(np.arange(6),2);y=np.tile([0,1],6)
        x=rng.normal(size=(12,5));x[:,0]+=y
        z=rng.normal(size=(4,5))
        _,p,m,folds,_=nested_paired_classifier(x,y,groups,z,4)
        for row in folds.itertuples():
            self.assertNotIn(str(row.test_patient),row.training_patients.split(";"))
        linear=((z-np.array(m["means"]))/m["scales"])@m["coefficients"]+m["intercept"]
        np.testing.assert_allclose(p,1/(1+np.exp(-linear)),atol=1e-12)


if __name__=="__main__":unittest.main()
