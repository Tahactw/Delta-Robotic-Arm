"""Static contract: cad STEP header identity/schema (#316).

Stdlib only; reads only the first few KB, never parses the assembly.
"""
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
STEP = ROOT / "cad" / "Delta_X_1_-_v2.STEP"
HEADER_BYTES = 8192


def errors(header, size):
    errs = []
    if not header.startswith("ISO-10303-21;"):
        errs.append("header does not start ISO-10303-21;")
    if "FILE_DESCRIPTION" not in header or "AP214" not in header:
        errs.append("FILE_DESCRIPTION / STEP AP214 missing")
    if "FILE_SCHEMA" not in header or "AUTOMOTIVE_DESIGN" not in header:
        errs.append("FILE_SCHEMA AUTOMOTIVE_DESIGN missing")
    if "FILE_NAME" not in header or "'Delta X 1.STEP'" not in header:
        errs.append("FILE_NAME 'Delta X 1.STEP' missing")
    if "SwSTEP 2.0" not in header or "SolidWorks 2020" not in header:
        errs.append("SwSTEP 2.0 / SolidWorks 2020 identity missing")
    endsec = header.find("ENDSEC;")
    data = header.find("DATA;")
    if endsec < 0 or data < 0 or endsec > data:
        errs.append("header ENDSEC; must precede DATA;")
    if size <= 1_000_000:
        errs.append("STEP file size not non-trivial (>1 MB)")
    return errs


class StepHeaderContract(unittest.TestCase):
    def setUp(self):
        with STEP.open("rb") as fh:
            self.header = fh.read(HEADER_BYTES).decode("utf-8", "replace")
        self.size = STEP.stat().st_size

    def test_step_header_contract(self):
        self.assertEqual(errors(self.header, self.size), [])

    def test_mutations_fail(self):
        self.assertTrue(errors(self.header.replace("AUTOMOTIVE_DESIGN", "OTHER_SCHEMA"),
                               self.size))
        self.assertTrue(errors(self.header.replace("'Delta X 1.STEP'", "'Other.STEP'"),
                               self.size))
        truncated = self.header.split("ENDSEC;")[0]
        self.assertTrue(errors(truncated, self.size))


if __name__ == "__main__":
    unittest.main()
