import os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
MD=os.path.join(ROOT,"ros2/README.md")
# (anchor in README, path relative to repo root that must exist)
REFS=[
 ("`delta_description/urdf/delta.urdf.xacro`","ros2/delta_description/urdf/delta.urdf.xacro"),
 ("`gazebo-dynamic/scripts/kinematics.py`","gazebo-dynamic/scripts/kinematics.py"),
 ("`plugin/DeltaControl.cc`","gazebo-dynamic/plugin/DeltaControl.cc"),
 ("`delta_description/config/controllers.yaml`","ros2/delta_description/config/controllers.yaml"),
 ("`delta_bridge/conversions.py`","ros2/delta_bridge/delta_bridge/conversions.py"),
 ("`python3 -m unittest discover -s ros2/tests`","ros2/tests"),
 ("`gazebo-dynamic/hardware_interface.json`","gazebo-dynamic/hardware_interface.json"),
]
def problems(md,exists):
 p=[]
 for anchor,path in REFS:
  if anchor not in md: p.append("anchor "+anchor)
  if not exists(path): p.append("missing "+path)
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(MD).read(),lambda p: os.path.exists(os.path.join(ROOT,p))),[])
 def test_mutations(self):
  md=open(MD).read()
  self.assertTrue(problems(md.replace("delta.urdf.xacro","delta2.urdf.xacro"),lambda p: True))
  self.assertTrue(problems(md,lambda p: p!="ros2/tests"))
if __name__=="__main__": unittest.main()
