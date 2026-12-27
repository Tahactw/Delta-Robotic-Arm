import os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
YAML=os.path.join(ROOT,"ros2/delta_description/config/controllers.yaml")
XACRO=os.path.join(ROOT,"ros2/delta_description/urdf/delta.urdf.xacro")
def problems(yaml_text,xacro):
 p=[]
 m=re.search(r"joints: \[([^\]]+)\]",yaml_text)
 joints=[j.strip() for j in m.group(1).split(",")] if m else []
 if joints!=["motor0","motor1","motor2"]: p.append("yaml joints")
 for j in joints:
  if not re.search(rf"^      {j}: \{{trajectory: 0\.05, goal: 0\.02\}}$",yaml_text,re.M): p.append("constraints "+j)
 xacro_joints=re.findall(r'<joint name="([^"]+)"',xacro)
 motors=[j for j in xacro_joints if re.fullmatch(r"motor\d",j)]
 if motors!=joints: p.append("xacro motor parity")
 if set(xacro_joints)-set(motors)!={"motor${i}","cup_fixed","platform_fixed"}: p.append("xacro fixed joints")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(YAML).read(),open(XACRO).read()),[])
 def test_mutations(self):
  y,x=open(YAML).read(),open(XACRO).read()
  self.assertTrue(problems(y.replace("motor2]","motor3]"),x))
  self.assertTrue(problems(y,x.replace('<joint name="motor1"','<joint name="motor_1"')))
if __name__=="__main__": unittest.main()
