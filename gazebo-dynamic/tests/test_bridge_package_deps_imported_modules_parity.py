import ast,os,unittest,xml.etree.ElementTree as ET
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
PKG=os.path.join(ROOT,"ros2/delta_bridge/package.xml")
NODE=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/bridge_node.py")
def problems(pkg_text,node_text):
 p=[]; root=ET.fromstring(pkg_text)
 depends={d.text for d in root.findall("depend")}
 if depends!={"rclpy","std_msgs","trajectory_msgs"}: p.append("depends")
 if root.findtext("buildtool_depend")!="ament_python": p.append("buildtool")
 mods=set()
 for n in ast.walk(ast.parse(node_text)):
  if isinstance(n,ast.Import):
   mods.update(a.name.split(".")[0] for a in n.names)
  elif isinstance(n,ast.ImportFrom) and n.module and n.level==0:
   mods.add(n.module.split(".")[0])
 if mods!={"rclpy","std_msgs","trajectory_msgs","gz"}: p.append("imported modules")
 # Parity: every declared depend is imported; gz is the only undeclared import.
 if not depends<=mods: p.append("depend not imported")
 if mods-depends!={"gz"}: p.append("undeclared import divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(PKG).read(),open(NODE).read()),[])
 def test_mutations(self):
  pkg,node=open(PKG).read(),open(NODE).read()
  self.assertTrue(problems(pkg.replace("<depend>std_msgs</depend>","<depend>sensor_msgs</depend>"),node))
  self.assertTrue(problems(pkg,node.replace("import rclpy","import rclpy2")))
if __name__=="__main__": unittest.main()
