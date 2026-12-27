"""preflight.py prerequisites vs seed_gate.py anchors parity (#1087).

Static only: AST/text, neither target imported/executed.
"""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
PREFLIGHT = GD / "scripts" / "preflight.py"
SEED_GATE = GD / "scripts" / "seed_gate.py"


def constants(path):
    tree = ast.parse(path.read_text(encoding="utf-8"))
    consts = {}
    for n in tree.body:
        if isinstance(n, ast.Assign) and isinstance(n.targets[0], ast.Name):
            try:
                consts[n.targets[0].id] = ast.literal_eval(n.value)
            except (ValueError, SyntaxError):
                pass
    return tree, consts


class PreflightSeedGateParity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        _, cls.pre = constants(PREFLIGHT)
        cls.gate_tree, cls.gate = constants(SEED_GATE)

    def test_preflight_prerequisite_names(self):
        self.assertEqual(len(self.pre["REQUIRED_FILES"]), 11)
        self.assertIn("run.sh", self.pre["REQUIRED_FILES"])
        self.assertIn("worlds/pickplace.sdf",
                      self.pre["REQUIRED_FILES"])
        self.assertEqual(self.pre["REQUIRED_MODULES"][:2],
                         ("numpy", "cv2"))
        tools = {t[0]: t[1] for t in self.pre["TOOLS"]}
        self.assertEqual(tools, {"gz": True, "ffmpeg": True,
                                 "Xvfb": False, "g++": False,
                                 "pkg-config": False})

    def test_seed_gate_anchors(self):
        self.assertEqual(self.gate["DEFAULT_SEEDS"], (7, 42))
        self.assertEqual(self.gate["DEFAULT_CAP"], 1.40)
        self.assertEqual(self.gate["DEFAULT_MIN_PICK_SUCCESS_PCT"],
                         100.0)
        self.assertEqual(self.gate["DEFAULT_MAX_CLOSURE_MEAN_MM"], 0.5)
        self.assertEqual(self.gate["DEFAULT_MAX_CLOSURE_MAX_MM"], 5.0)
        self.assertEqual(self.gate["DEFAULT_MAX_SATURATION_PCT"], 5.0)
        doc = ast.get_docstring(self.gate_tree) or ""
        self.assertIn("run_result_seed<N>.json", doc)
        self.assertIn("control_log_seed<N>.csv", doc)

    def test_divergence_pinned(self):
        # Divergence: preflight gates environment prerequisites,
        # seed_gate gates result metrics; neither set overlaps in
        # required-file names vs seeded result filenames.
        gate_text = SEED_GATE.read_text(encoding="utf-8")
        self.assertNotIn("REQUIRED_FILES", gate_text)
        pre_text = PREFLIGHT.read_text(encoding="utf-8")
        self.assertNotIn("DEFAULT_SEEDS", pre_text)


if __name__ == "__main__":
    unittest.main()
