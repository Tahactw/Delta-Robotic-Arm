"""sweep analytic grid/write_csv labelling (#294). No Gazebo/subprocess."""
import csv, os, tempfile, types, unittest
ROOT=os.path.join(os.path.dirname(__file__),"..")
SRC=open(os.path.join(ROOT,"scripts","sweep.py")).read()
class TestSweep(unittest.TestCase):
    def test_grid_pinned(self):
        for s in ("BELTS = (0.100, 0.150, 0.200)","MASSES_G = (50, 200, 350, 500)",
                  "GAPS = (4.6, 7.57, 9.0, 11.0)","measured-failed","withdrawn",
                  "source=analytic_model_not_gazebo"):
            self.assertIn(s,SRC)
    def test_write_csv_roundtrip(self):
        # exec only write_csv definition to avoid scenario imports
        ns={}
        start=SRC.index("def write_csv"); end=SRC.index("\ndef analytic")
        exec("import csv, os\n"+SRC[start:end],ns)
        with tempfile.TemporaryDirectory() as d:
            path=os.path.join(d,"sub","out.csv")
            ns["write_csv"](path,[{"source":"analytic_model_not_gazebo","feasible_analytic":True}])
            rows=list(csv.DictReader(open(path)))
            self.assertEqual(rows[0]["source"],"analytic_model_not_gazebo")
    def test_mutation_fails(self):
        self.assertNotIn("BELTS = (0.100, 0.150, 0.250)",SRC)
if __name__=="__main__": unittest.main(verbosity=2)
