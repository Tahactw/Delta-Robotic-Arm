import os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
XACRO=os.path.join(ROOT,"gazebo-dynamic/ros2/urdf/delta.urdf.xacro")
URDF=os.path.join(ROOT,"gazebo-dynamic/ros2/urdf/delta_robot.urdf")
def problems(xacro,urdf):
 p=[]
 xl=re.findall(r'<link name="([^"]+)"',xacro)
 ul=re.findall(r'<link name="([^"]+)"',urdf)
 if xl!=["base_link","${name}_link","effector_link"]: p.append("xacro links")
 if ul!=["base_link","upper0","rod0_0","rod0_1","upper1","rod1_0","rod1_1","upper2","rod2_0","rod2_1","platform"]: p.append("urdf links")
 # Exact divergence: only base_link is shared.
 if set(xl)&set(ul)!={"base_link"}: p.append("shared links divergence")
 motors=re.findall(r'<xacro:motor name="([^"]+)"',xacro)
 if [m+"_link" for m in motors]!=["motor_0_link","motor_1_link","motor_2_link"]: p.append("expanded motor links")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(XACRO).read(),open(URDF).read()),[])
 def test_mutations(self):
  x,u=open(XACRO).read(),open(URDF).read()
  self.assertTrue(problems(x.replace("effector_link","platform"),u))
  self.assertTrue(problems(x,u.replace('<link name="platform"','<link name="effector_link"')))
if __name__=="__main__": unittest.main()
