import os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
YAML=os.path.join(ROOT,"gazebo-dynamic/ros2/config/controllers.yaml")
URDF=os.path.join(ROOT,"gazebo-dynamic/ros2/urdf/delta_robot.urdf")
def problems(yaml_text,urdf):
 p=[]
 m=re.search(r"joints: \[([^\]]+)\]",yaml_text)
 joints=[j.strip() for j in m.group(1).split(",")] if m else []
 if joints!=["motor0","motor1","motor2"]: p.append("yaml joints")
 urdf_joints=re.findall(r'<joint name="([^"]+)"',urdf)
 if [j for j in urdf_joints if re.fullmatch(r"motor\d",j)]!=joints*2: p.append("urdf motor joints x2")
 if set(urdf_joints)-set(joints)!={"rod0_0_fixed","rod0_1_fixed","rod1_0_fixed","rod1_1_fixed","rod2_0_fixed","rod2_1_fixed","platform_fixed"}: p.append("urdf fixed joints")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(YAML).read(),open(URDF).read()),[])
 def test_mutations(self):
  y,u=open(YAML).read(),open(URDF).read()
  self.assertTrue(problems(y.replace("motor2]","motor3]"),u))
  self.assertTrue(problems(y,u.replace('<joint name="platform_fixed"','<joint name="platform"')))
if __name__=="__main__": unittest.main()
