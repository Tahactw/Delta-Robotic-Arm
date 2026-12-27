"""docs_path_check.py roots vs DOCS_AUDIT.md listed docs parity (#914).

AST/text only; the checker is never imported or executed. Extraction
logic is reimplemented here from the checker's pinned patterns.
"""
import ast
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
CHECKER = GD / "scripts" / "docs_path_check.py"
AUDIT = GD / "DOCS_AUDIT.md"
EXPECTED_EXTS = ["md", "py", "sh", "cc", "yaml", "yml", "json", "csv",
                 "sdf", "urdf", "xacro", "xml", "txt", "png", "mp4"]
EXPECTED_LISTED = {
    "gazebo-dynamic/", "gazebo-dynamic/README.md",
    "gazebo-dynamic/plugin/build.sh", "gazebo-dynamic/run.sh",
    "plugin/build.sh", "results/control_log.csv",
    "results/delta_gazebo.mp4", "results/delta_gazebo_h264.mp4",
    "results/run_result.json", "scripts/gen_world.py",
    "scripts/main.py", "worlds/pickplace.sdf",
}


def checker_patterns():
    tree = ast.parse(CHECKER.read_text(encoding="utf-8"))
    patterns = {}
    for n in tree.body:
        if isinstance(n, ast.Assign) and isinstance(n.targets[0], ast.Name) \
                and isinstance(n.value, ast.Call) and n.value.args \
                and isinstance(n.value.args[0], ast.Constant):
            patterns[n.targets[0].id] = n.value.args[0].value
    return tree, patterns


def extract_paths(text, token_pat, ext_pat):
    out = []
    for tok in re.findall(token_pat, text):
        tok = tok.strip(".,;:()")
        if "/" not in tok or "=" in tok or "$" in tok \
                or tok.startswith(("http", "/", "-")):
            continue
        if re.search(ext_pat, tok) or tok.endswith("/"):
            out.append(tok)
    return sorted(set(out))


class DocsPathCheckParity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tree, cls.patterns = checker_patterns()
        cls.checker_text = CHECKER.read_text(encoding="utf-8")
        cls.listed = extract_paths(AUDIT.read_text(encoding="utf-8"),
                                   cls.patterns["TOKEN"],
                                   cls.patterns["EXT"])

    def test_checker_roots_and_extensions(self):
        self.assertIn('root/"gazebo-dynamic"/"DOCS_AUDIT.md"',
                      self.checker_text)
        self.assertIn('root/"gazebo-dynamic"/"FILE_MAP.md"',
                      self.checker_text)
        self.assertIn("parents[2]", self.checker_text)
        exts = re.search(r"\\\.\(([^)]+)\)\$", self.patterns["EXT"])
        self.assertEqual(exts.group(1).split("|"), EXPECTED_EXTS)
        self.assertEqual(self.patterns["GENERATED"],
                         r"(^|/)results/.*\.(mp4|png)$")

    def test_audit_listed_docs_exact_set(self):
        self.assertEqual(set(self.listed), EXPECTED_LISTED)

    def test_listed_docs_exist_generated_skipped(self):
        generated = re.compile(self.patterns["GENERATED"])
        for rel in self.listed:
            clean = rel[2:] if rel.startswith("./") else rel
            if generated.search(clean):
                continue  # run outputs, not committed (checker rule)
            self.assertTrue((ROOT / clean).exists()
                            or (GD / clean).exists(), rel)


if __name__ == "__main__":
    unittest.main()
