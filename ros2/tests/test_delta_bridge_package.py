import ast, os, unittest, xml.etree.ElementTree as ET
ROOT=os.path.join(os.path.dirname(__file__),"..","delta_bridge")
class TestPackage(unittest.TestCase):
    def setUp(self):
        self.pkg=ET.parse(os.path.join(ROOT,"package.xml")).getroot()
        self.setup_src=open(os.path.join(ROOT,"setup.py")).read()
    def test_metadata_agree(self):
        for tag in ("name","version","license"):
            self.assertIn(f'"{self.pkg.findtext(tag)}"',self.setup_src,tag)
        maint=self.pkg.find("maintainer")
        self.assertIn(f'"{maint.text}"',self.setup_src)
        self.assertIn(f'"{maint.get("email")}"',self.setup_src)
    def test_resource_marker(self):
        name=self.pkg.findtext("name")
        self.assertTrue(os.path.isfile(os.path.join(ROOT,"resource",name)))
    def test_entry_point(self):
        self.assertIn('"bridge_node = delta_bridge.bridge_node:main"',self.setup_src)
        tree=ast.parse(open(os.path.join(ROOT,"delta_bridge","bridge_node.py")).read())
        self.assertIn("main",[n.name for n in tree.body if isinstance(n,ast.FunctionDef)])
    def test_deps(self):
        deps={d.text for d in self.pkg.findall("depend")}
        self.assertTrue({"rclpy","std_msgs","trajectory_msgs"}<=deps,deps)
if __name__=="__main__": unittest.main(verbosity=2)
