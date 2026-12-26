"""Static contract: cad STEP entity inventory (#472). No CAD load."""
import collections
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
STEP = ROOT / "cad" / "Delta_X_1_-_v2.STEP"
TOTAL = 171545
TYPES = {"MANIFOLD_SOLID_BREP": 54, "CLOSED_SHELL": 54,
         "ADVANCED_FACE": 4508, "CARTESIAN_POINT": 55881}


def check(text):
    errors = []
    if text.count("\nDATA;") != 1:
        errors.append("DATA; section not exactly once")
    if text.count("ENDSEC;") != 2:
        errors.append("ENDSEC; count != 2 (header + data)")
    if not text.rstrip().endswith("END-ISO-10303-21;"):
        errors.append("file does not end with END-ISO-10303-21;")
    ids = re.findall(r"(?m)^#(\d+)\s*=", text)
    if len(ids) != TOTAL:
        errors.append(f"entity count {len(ids)} != {TOTAL}")
    if len(set(ids)) != len(ids):
        errors.append("duplicate entity ids")
    refs = set(re.findall(r"#(\d+)", text))
    if refs - set(ids):
        errors.append(f"{len(refs - set(ids))} unresolved references")
    types = collections.Counter(
        re.findall(r"(?m)^#\d+\s*=\s*([A-Z_0-9]+)\s*\(", text))
    for name, want in TYPES.items():
        if types[name] != want:
            errors.append(f"{name} count {types[name]} != {want}")
    return errors


class TestStepEntityInventoryContract(unittest.TestCase):
    def setUp(self):
        self.text = STEP.read_text(errors="replace")

    def test_contract(self):
        self.assertEqual(check(self.text), [])

    def test_mutations_fail(self):
        lines = self.text.splitlines(True)
        idx = next(i for i, ln in enumerate(lines) if ln.startswith("#1 "))
        self.assertTrue(check("".join(lines[:idx] + lines[idx + 1:])))
        self.assertTrue(check(self.text.replace("#2 =", "#1 =", 1)))


if __name__ == "__main__":
    unittest.main()
