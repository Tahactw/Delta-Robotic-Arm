import ast,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
XACRO=os.path.join(ROOT,"ros2/delta_description/urdf/delta.urdf.xacro")
CONV=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/conversions.py")
def problems(xacro,conv_text):
 p=[]
 joints=re.findall(r'<joint name="([^"]+)"',xacro)
 motors=[j for j in joints if re.fullmatch(r"motor\d",j)]
 if motors!=["motor0","motor1","motor2"]: p.append("xacro motor order")
 if set(joints)-set(motors)!={"motor${i}","cup_fixed","platform_fixed"}: p.append("xacro other joints")
 vals={}
 for n in ast.parse(conv_text).body:
  if isinstance(n,ast.Assign) and isinstance(n.targets[0],ast.Name) and n.targets[0].id=="JOINT_NAMES":
   vals["JOINT_NAMES"]=ast.literal_eval(n.value)
 if vals.get("JOINT_NAMES")!=tuple(motors): p.append("JOINT_NAMES parity")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(XACRO).read(),open(CONV).read()),[])
 def test_mutations(self):
  x,conv=open(XACRO).read(),open(CONV).read()
  self.assertTrue(problems(x.replace('<joint name="motor2"','<joint name="motor3"'),conv))
  self.assertTrue(problems(x,conv.replace('"motor0", "motor1", "motor2"','"motor1", "motor0", "motor2"')))
if __name__=="__main__": unittest.main()
