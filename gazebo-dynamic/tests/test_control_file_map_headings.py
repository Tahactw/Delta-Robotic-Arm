"""CONTROL.md headings vs FILE_MAP.md heading anchors parity (#1313)."""
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
A_HEADINGS = ['# Control upgrade (#5) — Agent 2, Squad 1', '## Baseline being beaten (main 9589105, from repo evidence)', '## What changed', '## Tests', '## Honest limits', '## Gate repair (2026-12-24, Agent 1 under Dash P-sim-A)', '## Control realism (#56)', '## PID vs PD metrics (#84)']
B_HEADINGS = ['# خريطة ملفات المحاكاة — gazebo-dynamic', '## الصورة الكلية', '## التوثيق', '## التشغيل والإضافة', '## سكربتات Python', '## الاختبارات والعالم', '## النتائج المرجعية', '## ملفات مولّدة غير موجودة في الشجرة', '## قواعد عملية مستنتجة من الخريطة', '## حدود الخريطة']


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
        errs.append(f"CONTROL.md headings drifted: {headings(a_text)}")
    if headings(b_text) != B_HEADINGS:
        errs.append(f"FILE_MAP.md headings drifted: {headings(b_text)}")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.a = (GD / "CONTROL.md").read_text()
        self.b = (GD / "FILE_MAP.md").read_text()

    def test_pinned(self):
        self.assertEqual(errors(self.a, self.b), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.a + "\n## Extra heading\n", self.b))


if __name__ == "__main__":
    unittest.main()
