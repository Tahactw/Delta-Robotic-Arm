"""SUCTION_TIGHTNESS.md referenced paths existence parity (#1288)."""
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
REFERENCED = {'results/', 'scripts/suction_tightness.py', 'c·v/k', 'plugin/DeltaControl.cc', 'scripts/suction_seal.py'}
EXISTING_GD = {'results/', 'plugin/DeltaControl.cc', 'scripts/suction_tightness.py', 'scripts/suction_seal.py'}


def referenced(text):
    return {t.strip() for t in re.findall(r"`([^`]+)`", text)
            if "/" in t and " " not in t and "\n" not in t
            and ":" not in t and "*" not in t}


def errors(text, exists_gd):
    errs = []
    if referenced(text) != REFERENCED:
        errs.append(f"referenced paths drifted: {sorted(referenced(text))}")
    for rel in EXISTING_GD:
        if not exists_gd(rel):
            errs.append(f"referenced path missing: gazebo-dynamic/{rel}")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.text = (GD / "SUCTION_TIGHTNESS.md").read_text()

    def test_pinned(self):
        self.assertEqual(errors(self.text, lambda p: (GD / p).exists()), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.text.replace("scripts/suction_seal.py", "scripts/suction_seal2.py"),
                               lambda p: (GD / p).exists()))


if __name__ == "__main__":
    unittest.main()
