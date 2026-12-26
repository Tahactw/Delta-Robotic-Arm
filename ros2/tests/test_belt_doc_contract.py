"""Static contract: BELT.md topic/type/limits vs bridge source text (#304).

Text checks only; bridge code is never imported.
"""
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BELT = ROOT / "gazebo-dynamic" / "BELT.md"
BRIDGE = ROOT / "ros2" / "delta_bridge" / "delta_bridge"
GEN_WORLD = ROOT / "gazebo-dynamic" / "scripts" / "gen_world.py"

PAIRS = [
    ("/delta/belt_cmd_vel", '"/delta/belt_cmd_vel"'),
    ("std_msgs/Float64", "Float64"),
    ("/model/conveyor/link/belt/track_cmd_vel",
     '"/model/conveyor/link/belt/track_cmd_vel"'),
    ("gz.msgs.Double", "gz.msgs.Double"),
    ("[-1, 1]", "BELT_MIN, BELT_MAX = -1.0, 1.0"),
]


def errors(doc, bridge_text, gen_text):
    errs = []
    for doc_lit, code_lit in PAIRS:
        if doc_lit not in doc:
            errs.append(f"BELT.md missing {doc_lit}")
        if code_lit not in bridge_text:
            errs.append(f"bridge source missing {code_lit}")
    if "dropped with warning" not in doc:
        errs.append("BELT.md invalid-drop wording missing")
    if "dropped belt_cmd_vel" not in bridge_text:
        errs.append("bridge drop warning missing")
    if "0.10 m/s" not in doc:
        errs.append("BELT.md 0.10 m/s default missing")
    if "belt=0.10" not in gen_text:
        errs.append("gen_world belt=0.10 default missing")
    return errs


class BeltDocContract(unittest.TestCase):
    def setUp(self):
        self.doc = BELT.read_text()
        self.bridge = ((BRIDGE / "bridge_node.py").read_text()
                       + (BRIDGE / "conversions.py").read_text())
        self.gen = GEN_WORLD.read_text()

    def test_belt_doc_matches_bridge(self):
        self.assertEqual(errors(self.doc, self.bridge, self.gen), [])

    def test_mutations_fail(self):
        self.assertTrue(errors(self.doc.replace("[-1, 1]", "[-2, 2]"),
                               self.bridge, self.gen))
        self.assertTrue(errors(self.doc.replace("/delta/belt_cmd_vel", "/delta/belt2"),
                               self.bridge, self.gen))


if __name__ == "__main__":
    unittest.main()
