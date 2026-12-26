"""Synthetic tests for smoothness_report.py (#232). Synthetic data only."""
import importlib.util, sys, os, tempfile, unittest
from pathlib import Path
spec=importlib.util.spec_from_file_location("smoothness_report",os.path.join(os.path.dirname(__file__),"..","scripts","smoothness_report.py"))
sr=importlib.util.module_from_spec(spec); sys.modules["smoothness_report"]=sr; spec.loader.exec_module(sr)
class TestSmoothness(unittest.TestCase):
    def test_parse(self):
        self.assertEqual(sr.parse_seed(Path("control_log_seed42.csv")),42)
        self.assertIsNone(sr.parse_seed(Path("control_log.csv")))
        self.assertEqual(sr.parse_float(" 1.5 "),1.5)
        for bad in (None,"","x","nan","inf"): self.assertIsNone(sr.parse_float(bad))
    def test_stats(self):
        self.assertIsNone(sr.percentile_abs([],0.95))
        self.assertEqual(sr.percentile_abs([-1,2,-3,4],0.5),2)
        s=sr.series_stats([3.0,-4.0]); self.assertEqual((s.samples,s.max_abs,s.mean_abs),(2,4.0,3.5))
        self.assertAlmostEqual(s.rms,(12.5)**0.5)
        self.assertEqual(sr.series_stats([]).samples,0)
    def test_derivative_and_segments(self):
        t,v=sr.derivative([0,1,1,3],[0,2,9,8]); self.assertEqual(v,[2.0,-0.5])
        samples=[(0,0,None),(1,1,None),(1,9,None),(10,2,None),(11,3,None)]
        segs,dup,gaps=sr.split_segments(samples,2.0)
        self.assertEqual((len(segs),dup,gaps),(2,1,1))
    def test_analyse_synthetic_csv(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d,"control_log_seed7.csv")
            rows=["t,q0,q1,q2,tau0,tau1,tau2"]+[f"{i*0.01},{i*0.001},0,0,0.1,0,0" for i in range(20)]
            p.write_text("\n".join(rows)+"\n")
            r=sr.analyse_file(p,max_gap_s=0.1,cap=1.40,near_cap_fraction=0.95,max_vel_p95=1e9,max_jerk_p95=1e9,max_sign_changes_per_min=1e9)
            self.assertEqual((r.seed,r.rows),(7,20)); self.assertTrue(r.joints)
if __name__=="__main__": unittest.main(verbosity=2)
