import os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
GEN=os.path.join(ROOT,"gazebo-dynamic/ros2/gen_urdf.py")
URDF=os.path.join(ROOT,"gazebo-dynamic/ros2/urdf/delta_robot.urdf")
LINKS=["base_link","upper0","rod0_0","rod0_1","upper1","rod1_0","rod1_1","upper2","rod2_0","rod2_1","platform"]
JOINTS=["motor0","motor1","motor2","rod0_0_fixed","rod0_1_fixed","rod1_0_fixed","rod1_1_fixed","rod2_0_fixed","rod2_1_fixed","platform_fixed"]
def problems(gen,urdf):
 p=[]
 if re.findall(r'<link name="([^"]+)"',urdf)!=LINKS: p.append("urdf links")
 joints=re.findall(r'<joint name="([^"]+)"',urdf)
 # motor joints appear twice: URDF joint + ros2_control joint.
 if sorted(set(joints))!=sorted(JOINTS): p.append("urdf joints")
 if [joints.count(m) for m in ("motor0","motor1","motor2")]!=[2,2,2]: p.append("motor duplicates")
 for s in ('link("base_link"','link(f"upper{i}"','link(f"rod{i}_{j}"','link("platform"',
           '<joint name="motor{i}"','<joint name="rod{i}_{j}_fixed"','<joint name="platform_fixed"'):
  if s not in gen: p.append("gen "+s)
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(GEN).read(),open(URDF).read()),[])
 def test_mutations(self):
  gen,urdf=open(GEN).read(),open(URDF).read()
  self.assertTrue(problems(gen.replace('link("platform"','link("effector"'),urdf))
  self.assertTrue(problems(gen,urdf.replace('<link name="upper2"','<link name="upper3"')))
if __name__=="__main__": unittest.main()
