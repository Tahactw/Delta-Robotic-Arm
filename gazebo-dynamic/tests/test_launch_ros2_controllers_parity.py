import ast,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
LAUNCH=os.path.join(ROOT,"gazebo-dynamic/ros2/launch/delta_control.launch.py")
YAML=os.path.join(ROOT,"gazebo-dynamic/ros2/config/ros2_controllers.yaml")
def problems(launch,yaml_text):
 p=[]; spawners=[]
 for n in ast.walk(ast.parse(launch)):
  if isinstance(n,ast.Call) and isinstance(n.func,ast.Name) and n.func.id=="Node":
   kw={k.arg:k.value for k in n.keywords}
   if ast.literal_eval(kw["executable"])=="spawner":
    spawners.append(ast.literal_eval(kw["arguments"].elts[0]))
 if spawners!=["joint_state_broadcaster","delta_trajectory_controller"]: p.append("launch spawners")
 defined=set(re.findall(r"^    (\w+):\n      type:",yaml_text,re.M))
 if defined!={"joint_state_broadcaster","delta_effort_controller"}: p.append("yaml controllers")
 # Exact divergence: trajectory controller launched but not defined here;
 # effort controller defined but not launched.
 if set(spawners)&defined!={"joint_state_broadcaster"}: p.append("overlap divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(LAUNCH).read(),open(YAML).read()),[])
 def test_mutations(self):
  launch,y=open(LAUNCH).read(),open(YAML).read()
  self.assertTrue(problems(launch.replace("delta_trajectory_controller","delta_effort_controller"),y))
  self.assertTrue(problems(launch,y.replace("delta_effort_controller:","delta_trajectory_controller:")))
if __name__=="__main__": unittest.main()
