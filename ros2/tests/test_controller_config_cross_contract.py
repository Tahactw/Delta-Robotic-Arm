import os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
A=os.path.join(ROOT,"ros2/delta_description/config/controllers.yaml")
B=os.path.join(ROOT,"gazebo-dynamic/ros2/config/ros2_controllers.yaml")
def problems(a,b):
 p=[]
 for t in (a,b):
  if "joints: [motor0, motor1, motor2]" not in t: p.append("joints")
  if "joint_state_broadcaster/JointStateBroadcaster" not in t: p.append("broadcaster")
  if "position, velocity" not in t: p.append("state")
 for s in ("joint_trajectory_controller/JointTrajectoryController","update_rate: 100","command_interfaces: [position]","state_publish_rate: 50.0","action_monitor_rate: 20.0","allow_partial_joints_goal: false"):
  if s not in a: p.append(s)
 if a.count("{trajectory: 0.05, goal: 0.02}")!=3: p.append("constraints")
 for s in ("effort_controllers/JointGroupEffortController","update_rate: 1000","command_interfaces: [effort]","state_interfaces: [position, velocity, effort]"):
  if s not in b: p.append(s)
 if b.count("{p: 8.0, i: 1.2, d: 0.55, i_clamp: 0.03}")!=3: p.append("gains")
 return p
class T(unittest.TestCase):
 def test_configs(self): self.assertEqual(problems(open(A).read(),open(B).read()),[])
 def test_mutations(self):
  a,b=open(A).read(),open(B).read()
  self.assertTrue(problems(a.replace("motor2","motor3"),b))
  self.assertTrue(problems(a.replace("[position]","[effort]"),b))
  self.assertTrue(problems(a,b.replace("update_rate: 1000","update_rate: 100")))
  self.assertTrue(problems(a,b.replace("p: 8.0","p: 9.0",1)))
if __name__=="__main__": unittest.main()
