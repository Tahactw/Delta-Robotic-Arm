"""Static contract: root README canonical/STEP claims vs in-tree paths (#302).

Text/path checks only; no target code is imported or executed.
"""
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
STEP = "cad/Delta_X_1_-_v2.STEP"


def sections(text):
    canon = text.split("## Ground truth")[0]
    step = text.split("## Ground truth", 1)[1].split("\n## ", 1)[0] if "## Ground truth" in text else ""
    return canon, step


def referenced_paths(text):
    canon, step = sections(text)
    out = []
    for tok in re.findall(r"`([^`]+)`", canon + step):
        tok = tok.strip()
        if "/" in tok and " " not in tok and not tok.startswith(("http", "/")):
            out.append(tok.rstrip(".,;"))
    return out


def errors(text, exists):
    errs = []
    canon, _ = sections(text)
    if "Canonical simulation: [`gazebo-dynamic/`]" not in canon:
        errs.append("gazebo-dynamic/ not named canonical")
    if "superseded by" not in canon or "`pickplace/`" not in canon:
        errs.append("pickplace/ superseded wording missing")
    if STEP not in text:
        errs.append(f"STEP ground truth {STEP} not named")
    for p in referenced_paths(text):
        if not exists(p):
            errs.append(f"referenced path missing in-tree: {p}")
    return errs


class RootReadmeContract(unittest.TestCase):
    def setUp(self):
        self.text = (ROOT / "README.md").read_text()

    def exists(self, p):
        return (ROOT / p).exists()

    def test_readme_contract(self):
        self.assertEqual(errors(self.text, self.exists), [])

    def test_step_filename_exact(self):
        cad = sorted(x.name for x in (ROOT / "cad").iterdir() if x.suffix == ".STEP")
        self.assertEqual(cad, ["Delta_X_1_-_v2.STEP"])

    def test_mutations_fail(self):
        renamed = self.text.replace(STEP, "cad/Delta_X_renamed.STEP")
        self.assertTrue(errors(renamed, self.exists))
        flipped = self.text.replace(
            "Canonical simulation: [`gazebo-dynamic/`]",
            "Canonical simulation: [`pickplace/`]")
        self.assertTrue(errors(flipped, self.exists))


if __name__ == "__main__":
    unittest.main()
