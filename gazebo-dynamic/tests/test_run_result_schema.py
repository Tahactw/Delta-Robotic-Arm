"""Committed run_result seed7/42 schema consistency (#268). No new measured claim."""
import copy, json, os, unittest
from collections import Counter
ROOT=os.path.join(os.path.dirname(__file__),"..","results")
def load(seed):
    with open(os.path.join(ROOT,f"run_result_seed{seed}.json")) as f: return json.load(f)
def check(data,seed):
    assert data["seed"]==seed
    assert data["cubes"]==len(data["events"])==len(data["final"])
    assert data["sorted"]<=data["cubes"] and data["verified"]<=data["cubes"]
    assert sum(1 for v in data["final"].values() if v["in_correct_box"])==data["verified"]
    assert Counter(e["color"] for e in data["events"])==Counter(data["counts"])
    assert sum(data["counts"].values())==data["cubes"]
class TestRunResultSchema(unittest.TestCase):
    def test_both_seeds(self):
        a,b=load(7),load(42)
        self.assertEqual(set(a),set(b)); check(a,7); check(b,42)
    def test_mutations_fail(self):
        a=load(7)
        bad=copy.deepcopy(a); del bad["verified"]
        with self.assertRaises((KeyError,AssertionError)): check(bad,7)
        bad=copy.deepcopy(a); bad["verified"]=5
        with self.assertRaises(AssertionError): check(bad,7)
        bad=copy.deepcopy(a); bad["counts"]["red"]=3
        with self.assertRaises(AssertionError): check(bad,7)
if __name__=="__main__": unittest.main(verbosity=2)
