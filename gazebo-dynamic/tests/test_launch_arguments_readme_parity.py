import ast,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
LAUNCH=os.path.join(ROOT,"gazebo-dynamic/ros2/launch/delta_control.launch.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ros2/README.md")
def problems(launch,md):
 p=[]
 if "DeclareLaunchArgument" in launch or "LaunchConfiguration" in launch: p.append("declared arguments exist")
 args=[]
 for n in ast.walk(ast.parse(launch)):
  if isinstance(n,ast.keyword) and n.arg=="arguments":
   args.extend(e.value for e in n.value.elts)
 if args!=["joint_state_broadcaster","delta_trajectory_controller"]: p.append("spawner arguments")
 # Divergence: README has no launch-argument anchors at all.
 if re.search(r"argument",md,re.I): p.append("readme argument anchor")
 if "`launch/delta_control.launch.py` — spawner stub (sim/mock)." not in md: p.append("readme launch anchor")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(LAUNCH).read(),open(MD).read()),[])
 def test_mutations(self):
  launch,md=open(LAUNCH).read(),open(MD).read()
  self.assertTrue(problems(launch.replace("delta_trajectory_controller","delta_controller"),md))
  self.assertTrue(problems(launch,md+"\nLaunch argument: sim\n"))
if __name__=="__main__": unittest.main()
