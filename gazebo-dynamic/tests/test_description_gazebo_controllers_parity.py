import os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
A=os.path.join(ROOT,"ros2/delta_description/config/controllers.yaml")
B=os.path.join(ROOT,"gazebo-dynamic/ros2/config/controllers.yaml")
def controllers(text):
 return set(re.findall(r"^    (\w+):\n      type:",text,re.M))
def problems(a,b):
 p=[]
 if controllers(a)!={"joint_state_broadcaster","delta_controller"}: p.append("description set")
 if controllers(b)!={"joint_state_broadcaster","delta_trajectory_controller"}: p.append("gazebo set")
 if "update_rate: 100" not in a or "update_rate: 200" not in b: p.append("rates")
 if "state_publish_rate: 50.0" not in a or "state_publish_rate: 100.0" not in b: p.append("publish rates")
 if "stopped_velocity_tolerance: 0.05" not in a or "stopped_velocity_tolerance: 0.01" not in b: p.append("tolerances")
 for text in (a,b):
  if "type: joint_trajectory_controller/JointTrajectoryController" not in text: p.append("trajectory type")
  if "joints: [motor0, motor1, motor2]" not in text: p.append("joints")
  if "command_interfaces: [position]" not in text: p.append("position interface")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(A).read(),open(B).read()),[])
 def test_mutations(self):
  a,b=open(A).read(),open(B).read()
  self.assertTrue(problems(a.replace("delta_controller:","delta_trajectory_controller:"),b))
  self.assertTrue(problems(a,b.replace("update_rate: 200","update_rate: 100")))
if __name__=="__main__": unittest.main()
