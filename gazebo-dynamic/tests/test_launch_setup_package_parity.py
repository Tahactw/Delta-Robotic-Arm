import ast,os,unittest,xml.etree.ElementTree as ET
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
LAUNCH=os.path.join(ROOT,"gazebo-dynamic/ros2/launch/delta_control.launch.py")
SETUP=os.path.join(ROOT,"ros2/delta_bridge/setup.py")
PKG=os.path.join(ROOT,"ros2/delta_bridge/package.xml")
def problems(launch_text,setup_text,pkg_text):
 p=[]; nodes=[]; share=None
 for n in ast.walk(ast.parse(launch_text)):
  if isinstance(n,ast.Call) and isinstance(n.func,ast.Name) and n.func.id=="Node":
   kw={k.arg:ast.literal_eval(k.value) for k in n.keywords if k.arg in ("package","executable")}
   nodes.append((kw.get("package"),kw.get("executable")))
  if isinstance(n,ast.Call) and isinstance(n.func,ast.Name) and n.func.id=="get_package_share_directory":
   share=ast.literal_eval(n.args[0])
 if nodes!=[("controller_manager","ros2_control_node"),
            ("robot_state_publisher","robot_state_publisher"),
            ("controller_manager","spawner"),
            ("controller_manager","spawner")]: p.append("launch nodes")
 # Exact divergence pin: launch share dir is delta_ros2_control, not delta_bridge.
 if share!="delta_ros2_control": p.append("share dir divergence")
 if 'name="delta_bridge"' not in setup_text: p.append("setup name")
 if '"bridge_node = delta_bridge.bridge_node:main"' not in setup_text: p.append("entry point")
 if ET.fromstring(pkg_text).findtext("name")!="delta_bridge": p.append("package.xml name")
 if "bridge_node" in launch_text: p.append("bridge_node launched here (divergence changed)")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(LAUNCH).read(),open(SETUP).read(),open(PKG).read()),[])
 def test_mutations(self):
  launch,setup,pkg=open(LAUNCH).read(),open(SETUP).read(),open(PKG).read()
  self.assertTrue(problems(launch.replace("delta_ros2_control","delta_bridge"),setup,pkg))
  self.assertTrue(problems(launch,setup.replace("bridge_node =","bridge ="),pkg))
if __name__=="__main__": unittest.main()
