"""RUNBOOK.md headings vs README.md heading anchors parity (#1315)."""
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
A_HEADINGS = ['# Runbook — تشغيل `gazebo-dynamic` بشكل موثوق', '## 1) المتطلبات', '## 2) فحص البيئة قبل التشغيل (Preflight)', '## 3) بناء الـplugin', '## 4) التشغيل', '## 5) المخرجات المتوقعة', '## 6) معايير النجاح: 6/6 verified', '## 7) تشخيص أعطال شائعة', '## 8) حدود صادقة (مختصر)']
B_HEADINGS = ['# Delta Robot — Gazebo Dynamic Pick & Place', '## Honest limits', '## Run (Ubuntu 24.04)', '## Visuals / HUD / assets (issue #8, Agent 5)', '## Vision module (issue #4)', '## Throughput / payload scenarios (issue #6)', '## Vision realism (#55)']


def headings(text):
    out, fence = [], False
    for ln in text.splitlines():
        if ln.startswith("```"):
            fence = not fence
            continue
        if not fence and re.match(r"#{1,3} ", ln):
            out.append(ln.strip())
    return out


def errors(a_text, b_text):
    errs = []
    if headings(a_text) != A_HEADINGS:
        errs.append(f"RUNBOOK.md headings drifted: {headings(a_text)}")
    if headings(b_text) != B_HEADINGS:
        errs.append(f"README.md headings drifted: {headings(b_text)}")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.a = (GD / "RUNBOOK.md").read_text()
        self.b = (GD / "README.md").read_text()

    def test_pinned(self):
        self.assertEqual(errors(self.a, self.b), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.a + "\n## Extra heading\n", self.b))


if __name__ == "__main__":
    unittest.main()
