"""Static contract: delta_bridge setup.py/package.xml (#522). No exec."""
import ast
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PKG = ROOT / "ros2" / "delta_bridge"


def check(setup_text, xml_text):
    errors = []
    tree = ast.parse(setup_text)
    call = next((n for n in tree.body if isinstance(n, ast.Expr)
                 and isinstance(n.value, ast.Call)), None)
    if call is None:
        return ["setup() call missing"]
    kwargs = {}
    for kw in call.value.keywords:
        try:
            kwargs[kw.arg] = ast.literal_eval(kw.value)
        except (ValueError, SyntaxError):
            kwargs[kw.arg] = None
    if kwargs.get("name") != "delta_bridge":
        errors.append(f"setup name {kwargs.get('name')}")
    if kwargs.get("version") != "0.1.0":
        errors.append("setup version != 0.1.0")
    if kwargs.get("license") != "Apache-2.0":
        errors.append("setup license != Apache-2.0")
    scripts = (kwargs.get("entry_points") or {}).get("console_scripts", [])
    if scripts != ["bridge_node = delta_bridge.bridge_node:main"]:
        errors.append(f"console_scripts {scripts}")
    data_files = str(kwargs.get("data_files"))
    if "resource/delta_bridge" not in data_files:
        errors.append("resource marker missing from data_files")
    try:
        pkg = ET.fromstring(xml_text)
    except ET.ParseError as exc:
        return errors + [f"package.xml: {exc}"]
    if pkg.findtext("name") != "delta_bridge":
        errors.append("package.xml name mismatch")
    if pkg.findtext("version") != "0.1.0":
        errors.append("package.xml version != 0.1.0")
    if pkg.findtext("license") != "Apache-2.0":
        errors.append("package.xml license != Apache-2.0")
    if pkg.findtext("export/build_type") != "ament_python":
        errors.append("build_type != ament_python")
    depends = {el.text for el in pkg.findall("depend")}
    if not {"rclpy", "std_msgs", "trajectory_msgs"} <= depends:
        errors.append(f"depends {depends}")
    return errors


class TestDeltaBridgeSetupContract(unittest.TestCase):
    def setUp(self):
        self.setup = (PKG / "setup.py").read_text()
        self.xml = (PKG / "package.xml").read_text()

    def test_contract(self):
        self.assertEqual(check(self.setup, self.xml), [])

    def test_mutations_fail(self):
        self.assertTrue(check(self.setup.replace('version="0.1.0"', 'version="0.2.0"'),
                              self.xml))
        self.assertTrue(check(self.setup, self.xml.replace("<depend>rclpy</depend>", "")))


if __name__ == "__main__":
    unittest.main()
