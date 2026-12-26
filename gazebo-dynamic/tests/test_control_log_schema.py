"""control_log seed7/42 schema/torque-cap (#286). Evidence-schema only."""
import csv, math, os, unittest
ROOT=os.path.join(os.path.dirname(__file__),"..","results")
HEADER="t,q0,q1,q2,tau0,tau1,tau2,px,py,pz,suction,serr,closure_mm".split(",")
def check(rows):
    assert len(rows)>3000
    prev=-1.0
    for r in rows:
        vals={k:float(v) for k,v in r.items()}
        assert all(math.isfinite(v) for v in vals.values())
        assert vals["t"]>prev; prev=vals["t"]
        for i in range(3): assert abs(vals[f"tau{i}"])<=1.40+1e-9
        assert vals["suction"] in (0.0,1.0)
        assert vals["closure_mm"]>=0
class TestControlLog(unittest.TestCase):
    def load(self,seed):
        with open(os.path.join(ROOT,f"control_log_seed{seed}.csv"),newline="") as f:
            reader=csv.DictReader(f); self.assertEqual(reader.fieldnames,HEADER); return list(reader)
    def test_both_seeds(self):
        check(self.load(7)); check(self.load(42))
    def test_mutation_fails(self):
        rows=self.load(7)
        bad=[dict(r) for r in rows]; bad[10]["tau0"]="1.41"
        with self.assertRaises(AssertionError): check(bad)
        bad=[dict(r) for r in rows]; bad[10]["t"]=bad[9]["t"]
        with self.assertRaises(AssertionError): check(bad)
if __name__=="__main__": unittest.main(verbosity=2)
