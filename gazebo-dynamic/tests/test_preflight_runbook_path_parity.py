"""preflight.py prerequisite paths vs RUNBOOK.md paths parity (#915).

AST/text only; preflight is never run. Overlap and divergence between
the checked REQUIRED_FILES and RUNBOOK backticked paths are pinned.
"""
import ast
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
PREFLIGHT = GD / "scripts" / "preflight.py"
RUNBOOK = GD / "RUNBOOK.md"
EXPECTED_REQUIRED = (
    "README.md", "RUNBOOK.md", "run.sh", "plugin/DeltaControl.cc",
    "plugin/build.sh", "scripts/main.py", "scripts/gen_world.py",
    "scripts/kinematics.py", "scripts/vision.py",
    "scripts/validate_world.py", "worlds/pickplace.sdf",
)
EXPECTED_RUNBOOK = {
    "gazebo-dynamic/", "plugin/", "plugin/DeltaControl.cc",
    "plugin/build.sh", "results/", "results/control_log.csv",
    "results/delta_gazebo.mp4", "results/run_result.json",
    "results/run_result_seed42.json", "results/run_result_seed7.json",
    "worlds/pickplace.sdf",
}
TOKEN = re.compile(r"`([^`\s]+)`")
EXT = re.compile(r"\.(md|py|sh|cc|yaml|yml|json|csv|sdf|urdf|xacro|"
                 r"xml|txt|png|mp4)$")


def required_files():
    tree = ast.parse(PREFLIGHT.read_text(encoding="utf-8"))
    for n in tree.body:
        if isinstance(n, ast.Assign) \
                and getattr(n.targets[0], "id", None) == "REQUIRED_FILES":
            return tuple(ast.literal_eval(n.value))
    raise AssertionError("REQUIRED_FILES not found")


def runbook_paths():
    out = []
    for tok in TOKEN.findall(RUNBOOK.read_text(encoding="utf-8")):
        tok = tok.strip(".,;:()")
        if "/" not in tok or "=" in tok or "$" in tok \
                or tok.startswith(("http", "/", "-")):
            continue
        if EXT.search(tok) or tok.endswith("/"):
            out.append(tok)
    return set(out)


class PreflightRunbookParity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.required = required_files()
        cls.runbook = runbook_paths()

    def test_preflight_required_files_exact(self):
        self.assertEqual(self.required, EXPECTED_REQUIRED)

    def test_runbook_paths_exact_and_overlap_divergence(self):
        self.assertEqual(self.runbook, EXPECTED_RUNBOOK)
        overlap = set(self.required) & self.runbook
        self.assertEqual(overlap, {"plugin/DeltaControl.cc",
                                   "plugin/build.sh",
                                   "worlds/pickplace.sdf"})
        # Divergence pinned: preflight-only docs/scripts vs
        # runbook-only results outputs.
        self.assertIn("scripts/validate_world.py",
                      set(self.required) - self.runbook)
        self.assertIn("results/run_result_seed7.json",
                      self.runbook - set(self.required))

    def test_shared_and_required_paths_exist(self):
        for rel in self.required:
            self.assertTrue((GD / rel).exists(), rel)
        for rel in set(self.required) & self.runbook:
            self.assertTrue((GD / rel).exists(), rel)


if __name__ == "__main__":
    unittest.main()
