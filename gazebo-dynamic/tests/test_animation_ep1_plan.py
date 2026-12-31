"""ANIMATION_EP1_PLAN.md timing/voiceover contract (animation-ep1-A)."""
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
BEATS = ["hook", "problem", "reveal", "mechanism", "proof", "numbers", "close"]


def beats(doc):
    rows = re.findall(
        r"^\| (\w+) \| ([\d.]+) \| ([\d.]+) \| ([\d.]+) \|",
        doc, re.M)
    return [(b, float(s), float(e), float(d)) for b, s, e, d in rows]


def vo_words(doc):
    lines = re.findall(r'^- \w+ \([\d.-]+\): "([^"]+)"$', doc, re.M)
    return lines, sum(len(line.split()) for line in lines)


def errors(doc):
    errs = []
    rows = beats(doc)
    if [r[0] for r in rows] != BEATS:
        errs.append(f"beat order drifted: {[r[0] for r in rows]}")
    if rows and abs(sum(r[3] for r in rows) - 60.0) > 1e-9:
        errs.append("beat durations do not sum to 60.0 s")
    for (_, s, e, d), nxt in zip(rows, rows[1:] + [None]):
        if abs(e - s - d) > 1e-9:
            errs.append("beat start/end/duration mismatch")
        if nxt and abs(nxt[1] - e) > 1e-9:
            errs.append("beats are not contiguous")
    lines, words = vo_words(doc)
    if len(lines) != len(BEATS):
        errs.append(f"voiceover lines {len(lines)} != beats {len(BEATS)}")
    if not 100 <= words <= 160:
        errs.append(f"voiceover word count {words} outside plan band")
    for anchor in ["9:16", "1080x1920", "60.0 s", "-16 LUFS",
                   "42 characters", "Delta Robot"]:
        if anchor not in doc:
            errs.append(f"missing anchor {anchor}")
    return errs


class Plan(unittest.TestCase):
    def setUp(self):
        self.doc = (GD / "ANIMATION_EP1_PLAN.md").read_text()

    def test_pinned(self):
        self.assertEqual(errors(self.doc), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.doc.replace("| hook | 0.0 | 4.0 | 4.0 |",
                                                "| hook | 0.0 | 5.0 | 5.0 |")))


if __name__ == "__main__":
    unittest.main()
