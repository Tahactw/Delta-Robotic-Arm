import os,unittest,xml.etree.ElementTree as ET
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_description/urdf/delta.urdf.xacro")
X="{http://www.ros.org/wiki/xacro}"
def problems(text):
 p=[]; root=ET.fromstring(text)
 args={e.get("name"):e.get("default") for e in root.findall(f"{X}arg")}
 if args!={"sim":"true","hardware_plugin":"mock_components/GenericSystem"}: p.append("args")
 plugins=[e.text for e in root.iter("plugin")]
 if plugins!=["gz_ros2_control/GazeboSimSystem","$(arg hardware_plugin)"]: p.append("plugins")
 if root.find(f".//{X}if").get("value")!="$(arg sim)": p.append("if")
 if root.find(f".//{X}unless").get("value")!="$(arg sim)": p.append("unless")
 rc=root.find("ros2_control")
 if rc.get("name")!="DeltaSystem": p.append("system")
 joints=rc.findall("joint")
 if [j.get("name") for j in joints]!=["motor0","motor1","motor2"]: p.append("joints")
 for j in joints:
  if [e.get("name") for e in j.findall("command_interface")]!=["position"]: p.append("command")
  if [e.get("name") for e in j.findall("state_interface")]!=["position","velocity"]: p.append("state")
 pf=[j for j in root.findall("joint") if j.get("name")=="platform_fixed"][0]
 if pf.find("origin").get("xyz")!="0 0 0.3539": p.append("platform")
 if "URDF is a tree, a Delta loop closure is not" not in text: p.append("limit")
 return p
class T(unittest.TestCase):
 def test_contract(self): self.assertEqual(problems(open(SRC).read()),[])
 def test_mutations(self):
  t=open(SRC).read()
  for a,b in [("GazeboSimSystem","OtherSystem"),('default="true"','default="false"'),('name="motor2"','name="motor3"')]:
   self.assertTrue(problems(t.replace(a,b)))
  self.assertTrue(problems(t.replace('<state_interface name="velocity"/>','<state_interface name="velocity"/><state_interface name="effort"/>',1)))
if __name__=="__main__": unittest.main()
