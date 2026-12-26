"""Synthetic-fixture tests for seed_gate.py (#231). No seed run/physics claim."""
import importlib.util, sys, json, os, tempfile, unittest
from pathlib import Path
spec=importlib.util.spec_from_file_location("seed_gate",os.path.join(os.path.dirname(__file__),"..","scripts","seed_gate.py"))
sg=importlib.util.module_from_spec(spec); sys.modules["seed_gate"]=sg; spec.loader.exec_module(sg)
def fixture(d,seed=7,cubes=6,sorted_=6,verified=6,rows=((0.28,0.1),(0.30,0.2))):
    Path(d,f"run_result_seed{seed}.json").write_text(json.dumps({"seed":seed,"cubes":cubes,"sorted":sorted_,"verified":verified}))
    lines=["closure_mm,tau0,tau1,tau2"]+[f"{c},{t},0,0" for c,t in rows]
    Path(d,f"control_log_seed{seed}.csv").write_text("\n".join(lines)+"\n")
class TestSeedGate(unittest.TestCase):
    def test_parse_seeds(self):
        self.assertEqual(sg.parse_seeds("7,42"),[7,42]); self.assertEqual(sg.parse_seeds(" 7 , 7, 42 "),[7,42])
        for bad in ("","x","7,x"):
            with self.assertRaises(sg.DataError): sg.parse_seeds(bad)
    def test_pass_at_boundaries(self):
        with tempfile.TemporaryDirectory() as d:
            # closure mean exactly 0.5, max 5.0 boundary via custom thresholds; saturation 1/20=5%
            rows=[(0.0,1.40)]+[(0.5263157894736842,0.0)]*19
            fixture(d,rows=rows)
            r=sg.evaluate_seed(Path(d),7,sg.Thresholds(max_closure_max_mm=1.0))
            self.assertTrue(r.passed,r.failures); self.assertEqual(r.saturation_pct,5.0)
    def test_failures(self):
        with tempfile.TemporaryDirectory() as d:
            fixture(d,verified=5,rows=[(6.0,1.40)]*4)
            r=sg.evaluate_seed(Path(d),7,sg.Thresholds())
            self.assertFalse(r.passed); self.assertGreaterEqual(len(r.failures),3)
    def test_malformed(self):
        with tempfile.TemporaryDirectory() as d:
            with self.assertRaises(sg.DataError): sg.load_run_result(Path(d),7)
            Path(d,"run_result_seed7.json").write_text("{bad")
            with self.assertRaises(sg.DataError): sg.load_run_result(Path(d),7)
            Path(d,"run_result_seed7.json").write_text(json.dumps({"seed":42,"cubes":6,"sorted":6,"verified":6}))
            with self.assertRaises(sg.DataError): sg.load_run_result(Path(d),7)
            Path(d,"control_log_seed7.csv").write_text("closure_mm\nnan\n")
            with self.assertRaises(sg.DataError): sg.load_control_log(Path(d),7,1.40)
            Path(d,"control_log_seed7.csv").write_text("closure_mm,tau0\n")
            with self.assertRaises(sg.DataError): sg.load_control_log(Path(d),7,1.40)
if __name__=="__main__": unittest.main(verbosity=2)
