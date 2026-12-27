"""docs_path_check.py checked paths vs DOCS_AUDIT.md references (#1131).

Static only, distinct from #914: pins the default checked-doc pair
and that every audit-referenced path resolves (generated skipped).
"""
import ast
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts" / "docs_path_check.py"
AUDIT = GD / "DOCS_AUDIT.md"


def patterns():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    pats = {}
    for n in tree.body:
        if isinstance(n, ast.Assign) and isinstance(n.targets[0], ast.Name) \
                and isinstance(n.value, ast.Call) and n.value.args \
                and isinstance(n.value.args[0], ast.Constant):
            pats[n.targets[0].id] = n.value.args[0].value
    return pats


def extract(text, pats):
    out = []
    for tok in re.findall(pats["TOKEN"], text):
        tok = tok.strip(".,;:()")
        if "/" not in tok or "=" in tok or "$" in tok \
                or tok.startswith(("http", "/", "-")):
            continue
        if re.search(pats["EXT"], tok) or tok.endswith("/"):
            out.append(tok)
    return sorted(set(out))


class DocsPathCheckedPaths(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.script = SCRIPT.read_text(encoding="utf-8")
        cls.pats = patterns()
        cls.referenced = extract(AUDIT.read_text(encoding="utf-8"),
                                 cls.pats)

    def test_default_checked_pair(self):
        self.assertIn('root/"gazebo-dynamic"/"DOCS_AUDIT.md"',
                      self.script)
        self.assertIn('root/"gazebo-dynamic"/"FILE_MAP.md"',
                      self.script)
        self.assertTrue(AUDIT.exists())
        self.assertTrue((GD / "FILE_MAP.md").exists())

    def test_referenced_paths_resolve(self):
        generated = re.compile(self.pats["GENERATED"])
        self.assertGreaterEqual(len(self.referenced), 10)
        for rel in self.referenced:
            clean = rel[2:] if rel.startswith("./") else rel
            if generated.search(clean):
                continue
            self.assertTrue((ROOT / clean).exists()
                            or (GD / clean).exists(), rel)

    def test_generated_skip_divergence(self):
        # Divergence pinned: audit references generated mp4 outputs
        # the checker deliberately skips.
        generated = [r for r in self.referenced
                     if re.search(self.pats["GENERATED"], r)]
        self.assertEqual(generated, ["results/delta_gazebo.mp4",
                                     "results/delta_gazebo_h264.mp4"])


if __name__ == "__main__":
    unittest.main()
