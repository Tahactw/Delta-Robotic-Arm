"""LICENSE vs setup.py/package.xml maintainer-author inventory (#907).

Pins current strings exactly, including divergence: root LICENSE copyright
holder differs from the ROS2 package maintainer. No target is edited.
"""
import ast
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
INVENTORY = {
    "license_copyright": "Copyright (c) 2026 Taha Mohammed Naser",
    "license_name": "MIT License",
    "setup_maintainer": "Agent 4, Squad 1",
    "setup_maintainer_email": "agent4@squad1",
    "setup_license": "Apache-2.0",
    "package_maintainer": "Agent 4, Squad 1",
    "package_maintainer_email": "agent4@squad1",
    "package_license": "Apache-2.0",
}


def errors(license_text, setup_text, package_text):
    errs = []
    if INVENTORY["license_copyright"] not in license_text:
        errs.append("LICENSE copyright holder drifted")
    if not license_text.startswith(INVENTORY["license_name"]):
        errs.append("LICENSE name drifted")
    kwargs = {}
    for node in ast.walk(ast.parse(setup_text)):
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) \
                and node.func.id == "setup":
            kwargs = {kw.arg: ast.literal_eval(kw.value) for kw in node.keywords
                      if kw.arg in ("maintainer", "maintainer_email", "license")}
    root = ET.fromstring(package_text)
    maint = root.find("maintainer")
    got = {
        "setup_maintainer": kwargs.get("maintainer"),
        "setup_maintainer_email": kwargs.get("maintainer_email"),
        "setup_license": kwargs.get("license"),
        "package_maintainer": maint.text.strip() if maint is not None else None,
        "package_maintainer_email": maint.get("email") if maint is not None else None,
        "package_license": root.findtext("license"),
    }
    for k, v in got.items():
        if v != INVENTORY[k]:
            errs.append(f"{k}: {v!r} != pinned {INVENTORY[k]!r}")
    return errs


class Inventory(unittest.TestCase):
    def setUp(self):
        self.lic = (ROOT / "LICENSE").read_text()
        self.setup = (ROOT / "ros2/delta_bridge/setup.py").read_text()
        self.pkg = (ROOT / "ros2/delta_bridge/package.xml").read_text()

    def test_inventory_pinned(self):
        self.assertEqual(errors(self.lic, self.setup, self.pkg), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.lic.replace("Taha Mohammed Naser", "Someone Else"),
                               self.setup, self.pkg))
        self.assertTrue(errors(self.lic, self.setup.replace("Agent 4, Squad 1", "Agent 2"),
                               self.pkg))


if __name__ == "__main__":
    unittest.main()
