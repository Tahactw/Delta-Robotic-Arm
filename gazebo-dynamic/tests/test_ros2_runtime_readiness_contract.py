import os,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
DOC=os.path.join(ROOT,"gazebo-dynamic/ROS2_RUNTIME_READINESS.md")
LAUNCH=os.path.join(ROOT,"gazebo-dynamic/ros2/launch/delta_control.launch.py")
XACRO=os.path.join(ROOT,"gazebo-dynamic/ros2/urdf/delta.urdf.xacro")
def problems(doc,launch,xacro,tree):
 p=[]
 for anchor in ["delta_ros2_control","mock_components/GenericSystem","DeltaHardwareInterface","seed 7+42","1.40"]:
  if anchor not in doc: p.append("doc anchor "+anchor)
 if 'get_package_share_directory("delta_ros2_control")' not in launch: p.append("launch share pin")
 if "<plugin>mock_components/GenericSystem</plugin>" not in xacro: p.append("mock plugin pin")
 # Packaging fix pins (r3): delta_ros2_control package files exist.
 for rel in ["gazebo-dynamic/ros2/package.xml","gazebo-dynamic/ros2/CMakeLists.txt"]:
  if rel not in tree: p.append("packaging missing: "+rel)
 return p
class T(unittest.TestCase):
 def tree(self):
  out=[]
  for base,dirs,files in os.walk(ROOT):
   if ".git" in base: continue
   for f in files: out.append(os.path.relpath(os.path.join(base,f),ROOT))
  return out
 def test_contract(self):
  self.assertEqual(problems(open(DOC).read(),open(LAUNCH).read(),open(XACRO).read(),self.tree()),[])
 def test_mutations(self):
  doc,launch,xacro,tree=open(DOC).read(),open(LAUNCH).read(),open(XACRO).read(),self.tree()
  self.assertTrue(problems(doc.replace("mock_components/GenericSystem","x"),launch,xacro,tree))
  self.assertTrue(problems(doc,launch,xacro,[t for t in tree if t!="gazebo-dynamic/ros2/package.xml"]))
if __name__=="__main__": unittest.main()
