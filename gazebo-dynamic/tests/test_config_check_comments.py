"""config_check.py comment tokens vs CONTROL.md anchors parity (#3135)."""
import io
import tokenize
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
COMMENTS = [(1, '#!/usr/bin/env python3'), (74, '# Canonical belt speed is the run example ("seed 7, 6 cubes, belt'), (75, '# 100 mm/s"); the README also mentions the old 50 mm/s belt in a'), (76, '# before/after comparison table, which must not be read as current.'), (169, '# Belt speed: run.sh default vs README (mm/s) vs RUNBOOK (m/s).'), (190, '# Torque cap: README hard limit vs every SDF joint effort.'), (191, '# type: ignore[assignment]'), (202, '# Suction cap: README vs SDF tag when the generated world carries it.'), (203, '# type: ignore[assignment]'), (216, '# Seeds: default must be a validated seed; README/RUNBOOK sets must agree.'), (217, '# type: ignore[assignment]'), (218, '# type: ignore[assignment]'), (228, '# type: ignore[assignment]')]


def comments(script):
    return [(tok.start[0], tok.string)
            for tok in tokenize.generate_tokens(
                io.StringIO(script).readline)
            if tok.type == tokenize.COMMENT]


def errors(script, doc):
    errs = []
    if comments(script) != COMMENTS:
        errs.append(f"comments drifted: {comments(script)}")
    if "config_check" in doc:
        errs.append("CONTROL.md anchor presence drifted; update pin deliberately")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.s = (GD / "scripts/config_check.py").read_text()
        self.d = (GD / "CONTROL.md").read_text()

    def test_pinned(self):
        self.assertEqual(errors(self.s, self.d), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.s + "\n# x\n", self.d))


if __name__ == "__main__":
    unittest.main()
