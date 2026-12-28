import collections,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/conversions.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(src_text,md):
 p=[]; ind=[len(l)-len(l.lstrip(" ")) for l in src_text.splitlines() if l.strip()]
 if sorted(collections.Counter(ind).items())!=[(0, 33), (4, 61), (8, 18), (12, 6), (16, 1)]: p.append("indent-level inventory")
 if re.search(r"\bindent-level\b",md): p.append("md indent-level anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\n    zz=1\n",md))
  self.assertTrue(problems(src,md+"\nindent-level\n"))
if __name__=="__main__": unittest.main()
