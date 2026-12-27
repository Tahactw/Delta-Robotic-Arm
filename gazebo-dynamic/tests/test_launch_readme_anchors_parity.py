import ast,os,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
LAUNCH=os.path.join(ROOT,"gazebo-dynamic/ros2/launch/delta_control.launch.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ros2/README.md")
def problems(launch,md):
 p=[]; nodes=[]; share=None; spawners=[]
 for n in ast.walk(ast.parse(launch)):
  if isinstance(n,ast.Call) and isinstance(n.func,ast.Name) and n.func.id=="Node":
   kw={k.arg:k.value for k in n.keywords}
   nodes.append((ast.literal_eval(kw["package"]),ast.literal_eval(kw["executable"])))
   if ast.literal_eval(kw["executable"])=="spawner":
    spawners.append(ast.literal_eval(kw["arguments"].elts[0]))
  if isinstance(n,ast.Call) and isinstance(n.func,ast.Name) and n.func.id=="get_package_share_directory":
   share=ast.literal_eval(n.args[0])
 if spawners!=["joint_state_broadcaster","delta_trajectory_controller"]: p.append("spawners")
 if "`launch/delta_control.launch.py` — spawner stub (sim/mock)." not in md: p.append("readme launch anchor")
 if "joint_state_broadcaster +\n  joint_trajectory_controller (position command, 200 Hz manager)." not in md: p.append("readme controllers anchor")
 if "1. Launch: robot_state_publisher + gz sim + bridge" not in md: p.append("readme rsp next-stage")
 # Divergence: share dir delta_ros2_control and ros2_control_node not named in README.
 if share!="delta_ros2_control": p.append("share dir")
 for name in ("delta_ros2_control","ros2_control_node"):
  if name in md: p.append("readme names "+name)
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(LAUNCH).read(),open(MD).read()),[])
 def test_mutations(self):
  launch,md=open(LAUNCH).read(),open(MD).read()
  self.assertTrue(problems(launch.replace("delta_trajectory_controller","delta_controller"),md))
  self.assertTrue(problems(launch,md.replace("spawner stub","launch stub")))
if __name__=="__main__": unittest.main()
