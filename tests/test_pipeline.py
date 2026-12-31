import tempfile,unittest,sqlite3
from pathlib import Path
import numpy as np
import pandas as pd
from chemoproteomics.simulate import simulate,split_families
from chemoproteomics.statistics import bh,correct,infer,evaluate_calls,selectivity
from chemoproteomics.model import features,evaluate
from chemoproteomics.database import create_database

class PipelineTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ds=simulate()
        cls.split=split_families(cls.ds.compounds)
        cls.data,cls.correction=correct(cls.ds.measurements,cls.ds.references)
        cls.est=infer(cls.data)
    def test_reproducibility(self):
        other=simulate()
        pd.testing.assert_frame_equal(self.ds.measurements,other.measurements)
        pd.testing.assert_frame_equal(self.ds.references,other.references)
    def test_measurement_key(self):
        self.assertEqual(len(self.ds.measurements),120*36*6)
        self.assertFalse(self.ds.measurements.duplicated(["compound_id","site_id","replicate"]).any())
    def test_family_holdout(self):
        self.assertEqual(self.split.groupby("family_id").split.nunique().max(),1)
        self.assertEqual(self.split.groupby("split").family_id.nunique().to_dict(),{"train":9,"validation":3,"test":3})
    def test_bh(self):
        np.testing.assert_allclose(bh([.01,.04,.03,.002,np.nan]),[.02,.04,.04,.008,np.nan],equal_nan=True)
        with self.assertRaises(ValueError):bh([-.1])
    def test_missing_not_zero(self):
        missing=self.data.control_log2.isna()|self.data.treated_log2.isna()
        self.assertTrue(self.data.loc[missing,"corrected_delta"].isna().all())
        self.assertTrue(self.data.loc[~missing,"corrected_delta"].notna().all())
    def test_reference_correction(self):
        case=self.data.merge(self.ds.oracle,on=["compound_id","site_id"])
        raw=np.mean((case.raw_delta-case.latent_effect)**2)
        corrected=np.mean((case.corrected_delta-case.latent_effect)**2)
        self.assertLess(corrected,raw)
    def test_missing_calibration_rejected(self):
        with self.assertRaises(ValueError):correct(self.ds.measurements,self.ds.references.query("batch_id != 'B0'"))
    def test_minimum_pairs(self):
        x=pd.DataFrame({"compound_id":["x"]*3,"site_id":["s"]*3,"raw_delta":[1,1.1,.9],"corrected_delta":[1,1.1,.9]})
        out=infer(x)
        self.assertFalse(bool(out.hit.iloc[0]));self.assertTrue(np.isnan(out.q_value.iloc[0]))
    def test_zero_variance(self):
        x=pd.DataFrame({"compound_id":["x"]*6,"site_id":["s"]*6,"raw_delta":[1.]*6,"corrected_delta":[1.]*6})
        self.assertTrue(np.isnan(infer(x).p_value.iloc[0]))
    def test_threshold_and_fdr(self):
        h=self.est[self.est.hit]
        self.assertTrue((h.q_value<=.05).all());self.assertTrue((h.mean_effect>.4).all())
        self.assertTrue((h.n_pairs>=4).all())
    def test_features_ignore_outcomes(self):
        t1,x1=features(self.est,self.ds.compounds,self.ds.sites,self.split)
        changed=self.est.copy();changed["mean_effect"]=999;changed["hit"]=False;changed["q_value"]=0
        t2,x2=features(changed,self.ds.compounds,self.ds.sites,self.split)
        np.testing.assert_array_equal(x1,x2);self.assertEqual(len(x1),4320)
    def test_recorded_acquisition_budget(self):
        root=Path(__file__).resolve().parents[1]/"results"
        log=pd.read_csv(root/"acquisition_log.csv")
        metrics=pd.read_csv(root/"acquisition_metrics.csv")
        expected=set(self.split.query("split == 'train'").compound_id)
        self.assertTrue(set(log.compound_id)<=expected)
        self.assertFalse(log.duplicated(["seed","strategy","compound_id"]).any())
        self.assertTrue((log.groupby(["seed","strategy","round"]).size()==6).all())
        self.assertEqual(set(metrics.labelled_compounds),{12,18,24,30})
        initial=metrics.query("round == 0").pivot(index="seed",columns="strategy",values="test_observed_rmse")
        np.testing.assert_allclose(initial.random,initial.uncertainty)
    def test_database_integrity(self):
        with tempfile.TemporaryDirectory() as tmp:
            profile=selectivity(self.est,self.ds.sites)
            pred=self.est.head(3)[["compound_id","site_id"]].assign(model="dummy",prediction=0.)
            p=Path(tmp)/"test.sqlite"
            audit=create_database(p,self.ds,self.data,self.correction,self.est,profile,self.split,pred)
            self.assertEqual(audit["counts"]["measurement"],25920)
            self.assertEqual(audit["hit_view_count"],int(self.est.hit.sum()))
            con=sqlite3.connect(p)
            self.assertEqual(con.execute("PRAGMA integrity_check").fetchone()[0],"ok")
            con.close()
if __name__=="__main__":unittest.main()
