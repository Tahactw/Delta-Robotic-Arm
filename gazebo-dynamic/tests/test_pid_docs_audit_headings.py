"""PID.md headings vs DOCS_AUDIT.md heading anchors parity (#1314)."""
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
A_HEADINGS = ['# PID vs PD comparison (PID-A, issue #73)', '## Tuning (identical except ki)', '## Layer 1 — deterministic step bench (`scripts/pid_compare.py`)', '## Layer 2 — Gazebo same-scenario seed gates', '## Honest limits']
B_HEADINGS = ['# فحص اتساق توثيق المحاكاة — gazebo-dynamic', '## الخلاصة', '## ما هو متسق', '## الملاحظات', '### 1. مجلد العمل غير مذكور صراحة — أولوية عالية', '### 2. `run.sh` لا يبني الإضافة ولا يتحقق من وجودها — أولوية عالية', '### 3. متطلبات البناء أوسع من `libgz-sim8-dev` — أولوية عالية', '### 4. متطلبات التشغيل أوسع من قائمة التثبيت — أولوية متوسطة', '### 5. متغير `CUBES` غير موثّق — أولوية متوسطة', '### 6. النتائج تُستبدل كل تشغيل، ولا توجد أسماء خاصة بالبذرة — أولوية عالية', '### 7. كل تشغيل يعيد توليد ملف العالم — أولوية متوسطة', '### 8. سلوك الفشل غير موثّق — أولوية منخفضة', '## جدول التصحيح المقترح', '## التحقق النصي من كل أمر في README', '## حدود هذا الفحص']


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
        errs.append(f"PID.md headings drifted: {headings(a_text)}")
    if headings(b_text) != B_HEADINGS:
        errs.append(f"DOCS_AUDIT.md headings drifted: {headings(b_text)}")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.a = (GD / "PID.md").read_text()
        self.b = (GD / "DOCS_AUDIT.md").read_text()

    def test_pinned(self):
        self.assertEqual(errors(self.a, self.b), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.a + "\n## Extra heading\n", self.b))


if __name__ == "__main__":
    unittest.main()
