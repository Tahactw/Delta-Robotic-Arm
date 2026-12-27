import ast,os,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
MD=os.path.join(ROOT,"ros2/README.md")
LAUNCH=os.path.join(ROOT,"gazebo-dynamic/ros2/launch/delta_control.launch.py")
def problems(md,launch):
 p=[]
 for s in ("colcon build --packages-select delta_bridge","ros2 run delta_bridge bridge_node",
           "`delta_description/urdf/delta.urdf.xacro`","`delta_description/config/controllers.yaml`"):
  if s not in md: p.append("readme "+s)
 nodes=[]; share=None
 for n in ast.walk(ast.parse(launch)):
  if isinstance(n,ast.Call) and isinstance(n.func,ast.Name) and n.func.id=="Node":
   kw={k.arg:ast.literal_eval(k.value) for k in n.keywords if k.arg in ("package","executable")}
   nodes.append((kw.get("package"),kw.get("executable")))
  if isinstance(n,ast.Call) and isinstance(n.func,ast.Name) and n.func.id=="get_package_share_directory":
   share=ast.literal_eval(n.args[0])
 if share!="delta_ros2_control": p.append("launch share dir")
 if {pkg for pkg,_ in nodes}!={"controller_manager","robot_state_publisher"}: p.append("launch packages")
 # Exact divergence: README run path is delta_bridge/bridge_node;
 # launch never references it, and README never names launch packages.
 if "delta_bridge" in launch or "bridge_node" in launch: p.append("launch bridge divergence")
 if "controller_manager" in md or "delta_ros2_control" in md: p.append("readme launch divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(MD).read(),open(LAUNCH).read()),[])
 def test_mutations(self):
  md,launch=open(MD).read(),open(LAUNCH).read()
  self.assertTrue(problems(md.replace("ros2 run delta_bridge bridge_node","ros2 run delta_bridge node"),launch))
  self.assertTrue(problems(md,launch.replace("delta_ros2_control","delta_bridge")))
if __name__=="__main__": unittest.main()
