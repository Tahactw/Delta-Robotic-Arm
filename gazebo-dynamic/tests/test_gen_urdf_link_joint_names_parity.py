import os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
GEN=os.path.join(ROOT,"gazebo-dynamic/ros2/gen_urdf.py")
URDF=os.path.join(ROOT,"gazebo-dynamic/ros2/urdf/delta_robot.urdf")
def problems(gen,urdf):
 p=[]
 links=re.findall(r'<link name="([^"]+)"',urdf)
 joints=re.findall(r'<joint name="([^"]+)"',urdf)
 if links!=["base_link","upper0","rod0_0","rod0_1","upper1","rod1_0","rod1_1","upper2","rod2_0","rod2_1","platform"]: p.append("urdf links")
 if joints!=["motor0","rod0_0_fixed","rod0_1_fixed","motor1","rod1_0_fixed","rod1_1_fixed","motor2","rod2_0_fixed","rod2_1_fixed","platform_fixed","motor0","motor1","motor2"]: p.append("urdf joints")  # motors duplicated in ros2_control
 # Generator templates that expand to the committed names.
 for tpl in ['name="motor{i}"','name="rod{i}_{j}_fixed"','name="platform_fixed"','name="delta_robot"','name="DeltaSystem"']:
  if tpl not in gen: p.append("gen template "+tpl)
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(GEN).read(),open(URDF).read()),[])
 def test_mutations(self):
  gen,urdf=open(GEN).read(),open(URDF).read()
  self.assertTrue(problems(gen.replace('name="motor{i}"','name="motor_{i}"'),urdf))
  self.assertTrue(problems(gen,urdf.replace('<link name="platform"','<link name="platform_link"')))
if __name__=="__main__": unittest.main()
