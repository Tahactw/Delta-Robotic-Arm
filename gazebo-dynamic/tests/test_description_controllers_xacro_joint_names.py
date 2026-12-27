import os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
YAML=os.path.join(ROOT,"ros2/delta_description/config/controllers.yaml")
XACRO=os.path.join(ROOT,"ros2/delta_description/urdf/delta.urdf.xacro")
def problems(yaml_text,xacro):
 p=[]
 m=re.search(r"joints: \[([^\]]+)\]",yaml_text)
 joints=[j.strip() for j in m.group(1).split(",")] if m else []
 constraints=re.findall(r"^      (motor\d): \{trajectory:",yaml_text,re.M)
 if joints!=["motor0","motor1","motor2"] or constraints!=joints: p.append("yaml joint names")
 xj=re.findall(r'<joint name="([^"]+)"',xacro)
 if [j for j in xj if re.fullmatch(r"motor\d",j)]!=joints: p.append("xacro motor names")
 if set(xj)-set(joints)!={"motor${i}","cup_fixed","platform_fixed"}: p.append("xacro template/fixed names")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(YAML).read(),open(XACRO).read()),[])
 def test_mutations(self):
  y,x=open(YAML).read(),open(XACRO).read()
  self.assertTrue(problems(y.replace("motor1: {trajectory:","motor_1: {trajectory:"),x))
  self.assertTrue(problems(y,x.replace('<joint name="cup_fixed"','<joint name="cup"')))
if __name__=="__main__": unittest.main()
