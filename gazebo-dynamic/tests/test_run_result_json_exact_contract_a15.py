"""Static exact-pin contract gazebo-dynamic/results/run_result.json (#632)."""
import hashlib, json, unittest
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "gazebo-dynamic" / "results" / "run_result.json"
EXPECTED_SIZE = 1997
EXPECTED_SHA256 = "d73dda2bb8fd855cff14873364be7f2fded5d5edc05e01c7f4c13c6870ac882d"
HEADINGS = ['{', ' "counts": {', '  "red": 2,', '  "green": 2,', '  "blue": 2', ' },', ' "sorted": 6,', ' "cubes": 6,', ' "belt": 0.1,', ' "seed": 7,', ' "sim_time": 33.55000000000023,', ' "events": [', '  {', '   "cube": 0,', '   "color": "red",', '   "detect_x": -0.188409869753008,', '   "y": 0.009351625808390268,', '   "vel": 0.09113508776969842,', '   "t": 4.749999999999991', '  },', '  {', '   "cube": 1,', '   "color": "green",', '   "detect_x": -0.1831617188834731,', '   "y": 0.0273275428597681,', '   "vel": 0.1,', '   "t": 9.45', '  },', '  {', '   "cube": 2,', '   "color": "blue",', '   "detect_x": -0.18815415760052384,', '   "y": 0.019872594185464283,', '   "vel": 0.09485628017860648,', '   "t": 13.950000000000063', '  },', '  {', '   "cube": 3,', '   "color": "red",', '   "detect_x": -0.1783200806468928,', '   "y": -0.01880197272856362,', '   "vel": 0.1,', '   "t": 18.75000000000013', '  },', '  {', '   "cube": 4,', '   "color": "green",', '   "detect_x": -0.18848899179541695,', '   "y": -0.012832257656298675,', '   "vel": 0.0918241567214668,', '   "t": 23.150000000000194', '  },', '  {', '   "cube": 5,', '   "color": "blue",', '   "detect_x": -0.18831883866390742,', '   "y": 0.026714128531132014,', '   "vel": 0.09189550767986404,', '   "t": 27.75000000000026', '  }', ' ],', ' "final": {', '  "cube_0_red": {', '   "pos": [', '    -0.1324241489005578,', '    -0.17291727755934816,', '    0.24599998428434236', '   ],', '   "in_correct_box": true', '  },', '  "cube_1_green": {', '   "pos": [', '    -0.02260133875986083,', '    -0.1600738235838182,', '    0.24599998243817206', '   ],', '   "in_correct_box": true', '  },', '  "cube_2_blue": {', '   "pos": [', '    0.0928153240003274,', '    -0.16729795663649474,', '    0.2459999884842062', '   ],', '   "in_correct_box": true', '  },', '  "cube_3_red": {', '   "pos": [', '    -0.09438729970386724,', '    -0.14542153951405998,', '    0.2772355073391073', '   ],', '   "in_correct_box": true', '  },', '  "cube_4_green": {', '   "pos": [', '    0.01583369348677645,', '    -0.14394643792965478,', '    0.28072355497108287', '   ],', '   "in_correct_box": true', '  },', '  "cube_5_blue": {', '   "pos": [', '    0.11962996106299402,', '    -0.1362933095168346,', '    0.27783022389898754', '   ],', '   "in_correct_box": true', '  }', ' },', ' "verified": 6', '}']

TOP_KEYS = ["counts", "sorted", "cubes", "belt", "seed", "sim_time", "events", "final", "verified"]
COUNTS_KEYS = ["red", "green", "blue"]
EVENT_KEYS = ["cube", "color", "detect_x", "y", "vel", "t"]
def errors(text):
    errs=[]
    raw=text.encode()
    if len(raw)!=EXPECTED_SIZE: errs.append("exact size differs")
    if hashlib.sha256(raw).hexdigest()!=EXPECTED_SHA256: errs.append("exact whole-source pin differs")
    if HEADINGS:
        heads=text.splitlines()
        if heads!=HEADINGS: errs.append(f"headings: {heads}")
    try:
        data=json.loads(text)
    except Exception:
        errs.append("invalid json"); return errs
    if list(data)!=TOP_KEYS: errs.append(f"top keys: {list(data)}")
    if list(data.get("counts",{}))!=COUNTS_KEYS: errs.append("counts keys")
    if len(data.get("events",[]))!=6: errs.append("events count")
    for ev in data.get("events",[]):
        if list(ev)!=EVENT_KEYS: errs.append(f"event keys: {list(ev)}")
    if list(data.get("final",{}))!=[f"cube_{i}_{c}" for i,c in enumerate(["red","green","blue","red","green","blue"])]: errs.append("final keys")
    return errs
class Exact(unittest.TestCase):
    def setUp(self): self.text=SRC.read_text()
    def test_contract(self): self.assertEqual(errors(self.text),[])
    def test_mutations_fail(self):
        for app in ["Verified canonical.\n","تم التحقق.\n","extra line\n"]:
            self.assertTrue(errors(self.text+app),app)
        lines=self.text.splitlines(keepends=True)
        self.assertTrue(errors("".join(lines[1:])))
        self.assertTrue(errors("".join(lines[1:]+lines[:1])))
        self.assertTrue(errors(self.text+lines[0]))
        # same-length rewording of first alphabetic char
        t=list(self.text)
        for i,c in enumerate(t):
            if c.isalpha(): t[i]="X" if c!="X" else "Y"; break
        self.assertTrue(errors("".join(t)))
if __name__=="__main__": unittest.main()
