"""Synthetic tests for suction_tightness.py (#266). No physics claim."""
import importlib.util, json, os, sys, tempfile, unittest
from pathlib import Path
spec=importlib.util.spec_from_file_location("suction_tightness",os.path.join(os.path.dirname(__file__),"..","scripts","suction_tightness.py"))
st=importlib.util.module_from_spec(spec); sys.modules["suction_tightness"]=st; spec.loader.exec_module(st)
def fixture(d,rows,cubes=1,sorted_=1,verified=1):
    log=Path(d)/"control_log_seed7.csv"; res=Path(d)/"run_result_seed7.json"
    log.write_text("t,suction,serr\n"+"\n".join(rows)+"\n")
    res.write_text(json.dumps({"seed":7,"cubes":cubes,"sorted":sorted_,"verified":verified}))
    return log,res
class TestSuctionTightness(unittest.TestCase):
    def test_engaged_pass_and_reporting(self):
        with tempfile.TemporaryDirectory() as d:
            log,res=fixture(d,["0,0,-1","1,1,0.020","2,1,0.005","3,1,0.002","4,0,-1"])
            a=st.analyse_seed(log,res)
            self.assertTrue(a["pass"]); e=a["per_episode"][0]
            self.assertEqual(e["post_max_mm"],20.0); self.assertIsNotNone(e["post_mean_mm"]); self.assertIsNotNone(e["post_p95_mm"])
            self.assertLess(e["spring_proxy_max_n"],8.0)  # 8 N cap proxy labelling
            self.assertEqual(st.main(["--results-dir",d,"--seeds","7"]),0)
    def test_separated_at_release_fails_exit1(self):
        with tempfile.TemporaryDirectory() as d:
            log,res=fixture(d,["0,1,0.010","1,1,0.050","2,0,-1"])
            a=st.analyse_seed(log,res)
            self.assertFalse(a["pass"]); self.assertFalse(a["no_drop_proxy"])
            self.assertEqual(st.main(["--results-dir",d,"--seeds","7"]),1)
    def test_no_data_exit2(self):
        with tempfile.TemporaryDirectory() as d:
            self.assertEqual(st.main(["--results-dir",d,"--seeds","7"]),2)
if __name__=="__main__": unittest.main(verbosity=2)
