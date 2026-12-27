import ast,os,unittest,xml.etree.ElementTree as ET
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SETUP=os.path.join(ROOT,"ros2/delta_bridge/setup.py")
PKG=os.path.join(ROOT,"ros2/delta_bridge/package.xml")
def problems(setup_text,pkg_text):
 p=[]; root=ET.fromstring(pkg_text)
 if root.findtext("name")!="delta_bridge" or root.findtext("version")!="0.1.0": p.append("pkg name/version")
 if {d.text for d in root.findall("depend")}!={"rclpy","std_msgs","trajectory_msgs"}: p.append("depends")
 if root.findtext("buildtool_depend")!="ament_python": p.append("buildtool")
 if root.find("export/build_type").text!="ament_python": p.append("build_type")
 for s in ('name="delta_bridge"','version="0.1.0"',"packages=find_packages()",
           '"bridge_node = delta_bridge.bridge_node:main"',
           '("share/ament_index/resource_index/packages",',
           '["resource/delta_bridge"])','("share/delta_bridge", ["package.xml"])',
           'install_requires=["setuptools"]'):
  if s not in setup_text: p.append("setup "+s)
 # Divergence: runtime depends live only in package.xml, not install_requires.
 for dep in ("rclpy","std_msgs","trajectory_msgs"):
  if dep in setup_text: p.append("dep leaked into setup "+dep)
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SETUP).read(),open(PKG).read()),[])
 def test_mutations(self):
  setup,pkg=open(SETUP).read(),open(PKG).read()
  self.assertTrue(problems(setup.replace("bridge_node =","bridge ="),pkg))
  self.assertTrue(problems(setup,pkg.replace("<depend>rclpy</depend>","<depend>rclcpp</depend>")))
if __name__=="__main__": unittest.main()
