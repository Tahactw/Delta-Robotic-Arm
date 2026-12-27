import os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
A=os.path.join(ROOT,"gazebo-dynamic/ros2/config/controllers.yaml")
B=os.path.join(ROOT,"gazebo-dynamic/ros2/config/ros2_controllers.yaml")
def controllers(text):
 return set(re.findall(r"^    (\w+):\n      type:",text,re.M))
def problems(a,b):
 p=[]
 if controllers(a)!={"joint_state_broadcaster","delta_trajectory_controller"}: p.append("controllers.yaml set")
 if controllers(b)!={"joint_state_broadcaster","delta_effort_controller"}: p.append("ros2_controllers.yaml set")
 if "update_rate: 200" not in a or "update_rate: 1000" not in b: p.append("update rates")
 if "command_interfaces: [position]" not in a: p.append("a position interface")
 if "command_interfaces: [effort]" not in b: p.append("b effort interface")
 for text in (a,b):
  if "joints: [motor0, motor1, motor2]" not in text: p.append("joint list")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(A).read(),open(B).read()),[])
 def test_mutations(self):
  a,b=open(A).read(),open(B).read()
  self.assertTrue(problems(a.replace("update_rate: 200","update_rate: 1000"),b))
  self.assertTrue(problems(a,b.replace("delta_effort_controller:","delta_trajectory_controller:")))
if __name__=="__main__": unittest.main()
