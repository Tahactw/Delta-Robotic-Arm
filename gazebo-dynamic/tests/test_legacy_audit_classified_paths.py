"""LEGACY_AUDIT.md classified-paths existence recompute (#876).

Text only: every backticked path in the classification table's Files
column (braces expanded, globs matched) must exist under pickplace/.
"""
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DOC = ROOT / "pickplace" / "LEGACY_AUDIT.md"
CLASSES = {"legacy:active", "legacy:archive", "legacy:salvage"}


def expand_braces(token):
    m = re.search(r"\{([^{}]+)\}", token)
    if not m:
        return [token]
    out = []
    for alt in m.group(1).split(","):
        out.extend(expand_braces(token[:m.start()] + alt + token[m.end():]))
    return out


def classified_paths(text):
    section = text.split("## Classification by file group", 1)[1] \
                  .split("## Quarantine rules", 1)[0]
    paths = []
    for line in section.splitlines():
        cells = [c.strip() for c in line.strip().strip("|").split("|")]
        if len(cells) != 5 or cells[0] in ("Group", "---"):
            continue
        for token in re.findall(r"`([^`]+)`", cells[1]):
            # Strip trailing annotations like "(437,704 B)" are outside
            # backticks; tokens here are pure paths/globs/brace forms.
            paths.extend(expand_braces(token))
    return paths


class LegacyAuditPaths(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.text = DOC.read_text(encoding="utf-8")

    def test_canonical_vs_legacy_anchors_and_geometry(self):
        self.assertIn("Canonical: `gazebo-dynamic/`", self.text)
        self.assertIn("Legacy: `pickplace/`", self.text)
        self.assertIn("Rb 74.65 / Rp 34.7 / L1 129.9 / L2 315.7 mm",
                      self.text)

    def test_every_classified_path_exists(self):
        paths = classified_paths(self.text)
        self.assertGreaterEqual(len(paths), 20)
        for rel in paths:
            if "*" in rel:
                self.assertTrue(list((ROOT / "pickplace").glob(rel)), rel)
            elif "/" not in rel:
                # Bare basename annotation (e.g. `static.obj`): must
                # exist somewhere under pickplace/.
                self.assertTrue(
                    list((ROOT / "pickplace").rglob(rel)), rel)
            else:
                self.assertTrue((ROOT / "pickplace" / rel).exists(), rel)

    def test_only_three_spec_classes_used(self):
        used = set(re.findall(r"legacy:[a-z]+", self.text))
        self.assertEqual(used, CLASSES)


if __name__ == "__main__":
    unittest.main()
