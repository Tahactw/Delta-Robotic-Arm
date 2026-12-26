"""Static contract: THROUGHPUT.md verified point vs scenario.py (#314).

Stdlib text/AST parsing only; no target code is imported or executed.
"""
import ast
import re
import unittest
from pathlib import Path

GAZEBO = Path(__file__).resolve().parents[1]
DOC = GAZEBO / "THROUGHPUT.md"
SCENARIO = GAZEBO / "scripts" / "scenario.py"


def constants(path):
    tree = ast.parse(path.read_text())
    out = {}
    for node in tree.body:
        if isinstance(node, ast.Assign) and len(node.targets) == 1:
            target = node.targets[0]
            if isinstance(target, ast.Name):
                try:
                    out[target.id] = ast.literal_eval(node.value)
                except (ValueError, SyntaxError):
                    pass
    return out


def verified_section(doc):
    start = doc.find("Verified operating point")
    if start < 0:
        return ""
    end = doc.find("## Measured sweep", start)
    return doc[start:end if end > start else len(doc)]


def errors(doc, consts):
    errs = []
    regate = consts.get("REGATE") or {}
    if regate != {"belt_speed": 0.100, "mass_g": 50, "arrival_gap_s": 11.0,
                  "cubes": 12, "n_colors": 3}:
        errs.append(f"scenario.REGATE drifted: {regate}")
    section = verified_section(doc)
    if not section:
        errs.append("verified operating point section missing")
    belt_mm = round(regate.get("belt_speed", 0) * 1000)
    for needle in (f"{belt_mm} mm/s", f"{regate.get('mass_g')} g",
                   f"arrival gap {regate.get('arrival_gap_s')} s",
                   f"{regate.get('cubes')} cubes", f"{regate.get('n_colors')} colours",
                   "cycle 10.36 s/cube", "saturation 0.79%"):
        if needle not in section:
            errs.append(f"verified section missing {needle}")
    anchor = consts.get("MEASURED_CYCLE_S")
    if anchor != 8.73 or f"measured effective\ncycle {anchor} s" not in doc.replace("  ", " "):
        if anchor != 8.73 or f"{anchor} s" not in doc:
            errs.append("measured cycle anchor mismatch")
    gap = regate.get("arrival_gap_s", 0)
    jittered = gap * 0.85
    if f"{jittered:.2f} s" not in section:
        errs.append("jittered minimum gap arithmetic mismatch")
    ceiling = 60 / gap if gap else 0
    if f"{ceiling:.1f} cubes/min" not in section:
        errs.append("throughput ceiling arithmetic mismatch")
    per_color = consts.get("MAX_CLAIMED_PER_COLOR")
    if per_color != 4 or regate.get("cubes", 0) != per_color * regate.get("n_colors", 0):
        errs.append("12 cubes != 4/colour layer-1 max")
    if "4/colour" not in section:
        errs.append("4/colour layer-1 wording missing")
    # Withdrawn points stay labelled withdrawn/FAILED, never verified.
    if not re.search(r"150 mm/s, 200 g, gap 4\.6 s.*?FAILED.*?withdrawn", doc, re.S):
        errs.append("150 mm/s / 200 g / gap-4.6 point not FAILED+withdrawn")
    if not re.search(r"20-cube / gap 9\.0 s\s+claim is withdrawn", doc):
        errs.append("20-cube / gap-9.0 point not labelled withdrawn")
    if "150 mm/s" in section or "gap 9.0" in section:
        errs.append("withdrawn point presented as verified")
    return errs


class ThroughputDocContract(unittest.TestCase):
    def setUp(self):
        self.doc = DOC.read_text()
        self.consts = constants(SCENARIO)

    def test_throughput_doc_contract(self):
        self.assertEqual(errors(self.doc, self.consts), [])

    def test_mutations_fail(self):
        gap = self.doc.replace("arrival gap 11.0 s", "arrival gap 9.0 s")
        self.assertTrue(errors(gap, self.consts))
        label = self.doc.replace("withdrawn", "noted")
        self.assertTrue(errors(label, self.consts))
        anchor = self.doc.replace("8.73", "8.93")
        self.assertTrue(errors(anchor, self.consts))


if __name__ == "__main__":
    unittest.main()
