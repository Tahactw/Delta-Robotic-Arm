import os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
GEN=os.path.join(ROOT,"gazebo-dynamic/ros2/gen_urdf.py")
XACRO=os.path.join(ROOT,"gazebo-dynamic/ros2/urdf/delta.urdf.xacro")
def problems(gen,xacro):
 p=[]
 for s in ('link("base_link"','link(f"upper{i}"','link(f"rod{i}_{j}"','link("platform"',
           '<joint name="motor{i}"','<joint name="rod{i}_{j}_fixed"','<joint name="platform_fixed"',
           '<robot name="delta_robot">'):
  if s not in gen: p.append("gen "+s)
 motors=re.findall(r'<xacro:motor name="([^"]+)"',xacro)
 if motors!=["motor_0","motor_1","motor_2"]: p.append("xacro motors")
 for s in ('<link name="base_link"/>','<link name="${name}_link"/>','<link name="effector_link"/>',
           '<joint name="suction" type="fixed">','name="delta"'):
  if s not in xacro: p.append("xacro "+s)
 # Exact divergence: only base_link is a shared literal link name;
 # gen motors are motor{i} (no underscore), xacro motors motor_0..2.
 if "motor_0" in gen or 'name="motor{i}"' in xacro: p.append("naming divergence changed")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(GEN).read(),open(XACRO).read()),[])
 def test_mutations(self):
  gen,x=open(GEN).read(),open(XACRO).read()
  self.assertTrue(problems(gen.replace('link("platform"','link("effector_link"'),x))
  self.assertTrue(problems(gen,x.replace('name="motor_0"','name="motor0"')))
if __name__=="__main__": unittest.main()
