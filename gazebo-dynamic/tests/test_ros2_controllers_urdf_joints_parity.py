import os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
YAML=os.path.join(ROOT,"gazebo-dynamic/ros2/config/ros2_controllers.yaml")
URDF=os.path.join(ROOT,"gazebo-dynamic/ros2/urdf/delta_robot.urdf")
def problems(yaml_text,urdf):
 p=[]
 m=re.search(r"joints: \[([^\]]+)\]",yaml_text)
 joints=[j.strip() for j in m.group(1).split(",")] if m else []
 if joints!=["motor0","motor1","motor2"]: p.append("yaml joints")
 gains=re.findall(r"^      (motor\d): \{p: 8\.0, i: 1\.2, d: 0\.55, i_clamp: 0\.03\}$",yaml_text,re.M)
 if gains!=joints: p.append("gain keys")
 urdf_joints=re.findall(r'<joint name="([^"]+)"',urdf)
 if [j for j in urdf_joints if re.fullmatch(r"motor\d",j)]!=joints*2: p.append("urdf motor joints x2")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(YAML).read(),open(URDF).read()),[])
 def test_mutations(self):
  y,u=open(YAML).read(),open(URDF).read()
  self.assertTrue(problems(y.replace("motor2: {p:","motor3: {p:"),u))
  self.assertTrue(problems(y,u.replace('<joint name="motor0"','<joint name="motor_0"',1)))
if __name__=="__main__": unittest.main()
