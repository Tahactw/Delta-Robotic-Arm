"""Static contract: delta_bridge resource marker/package (#584). No exec."""
import ast
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PKG = ROOT / "ros2" / "delta_bridge"


def check(marker, xml_text, setup_text):
    errors = []
    if marker != b"":
        errors.append(f"resource marker not empty: {len(marker)} bytes")
    try:
        pkg = ET.fromstring(xml_text)
    except ET.ParseError as exc:
        return errors + [f"package.xml: {exc}"]
    name = pkg.findtext("name")
    if name != "delta_bridge":
        errors.append(f"package name {name}")
    tree = ast.parse(setup_text)
    call = next((n.value for n in tree.body if isinstance(n, ast.Expr)
                 and isinstance(n.value, ast.Call)), None)
    kwargs = {}
    for kw in call.keywords if call else []:
        try:
            kwargs[kw.arg] = ast.literal_eval(kw.value)
        except (ValueError, SyntaxError):
            kwargs[kw.arg] = None
    if kwargs.get("name") != name:
        errors.append("setup.py name != package.xml name")
    data_files = str(kwargs.get("data_files"))
    if "resource/delta_bridge" not in data_files:
        errors.append("data_files resource entry missing")
    if "share/ament_index/resource_index/packages" not in data_files:
        errors.append("ament resource index destination missing")
    scripts = (kwargs.get("entry_points") or {}).get("console_scripts", [])
    if scripts != ["bridge_node = delta_bridge.bridge_node:main"]:
        errors.append(f"console_scripts {scripts}")
    return errors


class TestDeltaBridgeResourceContract(unittest.TestCase):
    def setUp(self):
        self.marker = (PKG / "resource" / "delta_bridge").read_bytes()
        self.xml = (PKG / "package.xml").read_text()
        self.setup = (PKG / "setup.py").read_text()

    def test_contract(self):
        self.assertEqual(check(self.marker, self.xml, self.setup), [])

    def test_mutations_fail(self):
        self.assertTrue(check(b"x", self.xml, self.setup))
        self.assertTrue(check(self.marker, self.xml,
                              self.setup.replace("bridge_node =", "node =")))


if __name__ == "__main__":
    unittest.main()
