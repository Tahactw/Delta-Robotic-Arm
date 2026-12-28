import os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/conversions.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(src_text,md):
 p=[]; lines=src_text.splitlines()
 inv=(len(lines),max((len(l) for l in lines),default=0),sum(len(l) for l in lines))
 if inv!=(143, 103, 5804): p.append("physical-line inventory")
 if re.search(r"\bphysical-line\b",md): p.append("md physical-line anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\nzz\n",md))
  self.assertTrue(problems(src,md+"\nphysical-line\n"))
if __name__=="__main__": unittest.main()
