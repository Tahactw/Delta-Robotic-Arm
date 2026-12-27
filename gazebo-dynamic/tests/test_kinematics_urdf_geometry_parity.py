import ast,math,os,unittest,xml.etree.ElementTree as ET
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
KIN=os.path.join(ROOT,"gazebo-dynamic/scripts/kinematics.py")
URDF=os.path.join(ROOT,"gazebo-dynamic/ros2/urdf/delta_robot.urdf")
def problems(kin_text,urdf_text):
 p=[]; vals=None
 for n in ast.parse(kin_text).body:
  if isinstance(n,ast.Assign) and isinstance(n.targets[0],ast.Tuple) and [e.id for e in n.targets[0].elts]==["Rb","Rp","L1","L2"]:
   vals=ast.literal_eval(n.value)
 if vals!=(0.07465,0.0347,0.1299,0.3157): p.append("kinematics constants")
 root=ET.fromstring(urdf_text)
 lengths=[c.get("length") for c in root.iter("cylinder")]
 if lengths.count("0.1299")!=3: p.append("upper-arm lengths")
 if lengths.count("0.3157")!=6: p.append("forearm lengths")
 origins={}
 for j in root.iter("joint"):
  if j.get("name") in ("motor0","motor1","motor2") and j.get("type")=="revolute":
   origins[j.get("name")]=[float(v) for v in j.find("origin").get("xyz").split()]
 if set(origins)!={"motor0","motor1","motor2"}: p.append("motor joints")
 for name,(x,y,z) in origins.items():
  if abs(math.hypot(x,y)-0.07465)>1e-4: p.append("radius "+name)
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(KIN).read(),open(URDF).read()),[])
 def test_mutations(self):
  kin,urdf=open(KIN).read(),open(URDF).read()
  self.assertTrue(problems(kin.replace("0.1299","0.1300"),urdf))
  self.assertTrue(problems(kin,urdf.replace('length="0.3157"','length="0.3200"',1)))
  self.assertTrue(problems(kin,urdf.replace("0.07465","0.08000")))
if __name__=="__main__": unittest.main()
