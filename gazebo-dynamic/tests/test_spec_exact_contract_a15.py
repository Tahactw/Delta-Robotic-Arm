"""Static exact-pin contract SPEC.md (#516)."""
import hashlib, unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "SPEC.md"
EXPECTED_SIZE = 5994
EXPECTED_SHA256 = (
    "85c0cd1fde79b19e113c1bf8b3a8c990e542872816495f54e3e02a10c49760f6")
HEADINGS = [
    "# SPEC.md — Delta Robot shared specification",
    "## Architecture", "## API / interface contracts",
    "## Ownership to reduce conflicts", "## Merge gate",
    "## Pull queue protocol", "## Backpressure system (2026-12-26)",
    "### 1. Merge gate and control-domain mutex",
    "### 2. Queue buffer and fallback brake",
    "### 3. Ownership lease and legacy quarantine", "### 4. Metrics",
]


def errors(text):
    errs = []
    raw = text.encode()
    if len(raw) != EXPECTED_SIZE:
        errs.append("exact size differs")
    if hashlib.sha256(raw).hexdigest() != EXPECTED_SHA256:
        errs.append("exact whole-source pin differs")
    heads = [ln for ln in text.splitlines() if ln.startswith("#")]
    if heads != HEADINGS:
        errs.append(f"headings: {heads}")
    return errs


class SpecExact(unittest.TestCase):
    def setUp(self):
        self.text = SRC.read_text()

    def test_contract(self):
        self.assertEqual(errors(self.text), [])

    def test_mutations_fail(self):
        for app in ["Verified canonical.\n", "تم التحقق.\n",
                    "arbitrary extra line\n"]:
            self.assertTrue(errors(self.text + app), app)
        self.assertTrue(errors(self.text.replace(
            "## Merge gate\n", "", 1)))
        self.assertTrue(errors(self.text.replace(
            "## Merge gate", "## Merge gatz", 1)))
        lines = self.text.splitlines(keepends=True)
        self.assertTrue(errors("".join(lines[1:] + lines[:1])))


if __name__ == "__main__":
    unittest.main()
