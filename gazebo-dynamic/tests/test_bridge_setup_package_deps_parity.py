import ast,os,unittest,xml.etree.ElementTree as ET
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SETUP=os.path.join(ROOT,"ros2/delta_bridge/setup.py")
PKG=os.path.join(ROOT,"ros2/delta_bridge/package.xml")
def problems(setup_text,pkg_text):
 p=[]; root=ET.fromstring(pkg_text)
 pkg_deps={d.text for d in root.findall("depend")}
 if pkg_deps!={"rclpy","std_msgs","trajectory_msgs"}: p.append("package depends")
 if root.findtext("buildtool_depend")!="ament_python": p.append("buildtool")
 setup_deps=set()
 for n in ast.walk(ast.parse(setup_text)):
  if isinstance(n,ast.keyword) and n.arg=="install_requires":
   setup_deps={e.value for e in n.value.elts}
 if setup_deps!={"setuptools"}: p.append("setup install_requires")
 # Exact divergence: no dependency name is shared between the two files.
 if setup_deps & pkg_deps: p.append("dep overlap divergence")
 if "ament_python" in setup_text: p.append("buildtool in setup")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SETUP).read(),open(PKG).read()),[])
 def test_mutations(self):
  setup,pkg=open(SETUP).read(),open(PKG).read()
  self.assertTrue(problems(setup.replace('"setuptools"','"rclpy"'),pkg))
  self.assertTrue(problems(setup,pkg.replace("<depend>std_msgs</depend>","<depend>setuptools</depend>")))
if __name__=="__main__": unittest.main()
