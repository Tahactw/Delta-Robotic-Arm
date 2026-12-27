"""delta_bridge setup.py vs package.xml parity (#906). AST/XML only."""
import ast
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SETUP = ROOT / "ros2/delta_bridge/setup.py"
PACKAGE = ROOT / "ros2/delta_bridge/package.xml"


def setup_kwargs(text):
    tree = ast.parse(text)
    for node in ast.walk(tree):
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) \
                and node.func.id == "setup":
            return {kw.arg: ast.literal_eval(kw.value) for kw in node.keywords
                    if kw.arg in ("name", "version", "license", "maintainer",
                                  "maintainer_email", "entry_points")}
    return {}


def package_fields(text):
    root = ET.fromstring(text)
    maint = root.find("maintainer")
    return {
        "name": root.findtext("name"),
        "version": root.findtext("version"),
        "license": root.findtext("license"),
        "maintainer": maint.text.strip() if maint is not None else None,
        "maintainer_email": maint.get("email") if maint is not None else None,
    }


def errors(setup_text, package_text):
    errs = []
    s, p = setup_kwargs(setup_text), package_fields(package_text)
    for key in ("name", "version", "license", "maintainer", "maintainer_email"):
        if s.get(key) != p.get(key):
            errs.append(f"{key}: setup.py {s.get(key)!r} != package.xml {p.get(key)!r}")
    if s.get("name") != "delta_bridge" or s.get("license") != "Apache-2.0":
        errs.append("pinned name/license drifted")
    eps = s.get("entry_points", {}).get("console_scripts", [])
    if eps != ["bridge_node = delta_bridge.bridge_node:main"]:
        errs.append(f"console entry points drifted: {eps}")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.s = SETUP.read_text(); self.p = PACKAGE.read_text()

    def test_parity(self):
        self.assertEqual(errors(self.s, self.p), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.s.replace('license="Apache-2.0"', 'license="MIT"'), self.p))
        self.assertTrue(errors(self.s, self.p.replace("<name>delta_bridge</name>", "<name>bridge</name>")))


if __name__ == "__main__":
    unittest.main()
