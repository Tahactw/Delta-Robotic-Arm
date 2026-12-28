import ast,collections,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/conversions.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(src_text,md):
 p=[]; bools=[n.value for n in ast.walk(ast.parse(src_text)) if isinstance(n,ast.Constant) and isinstance(n.value,bool)]
 if (len(bools),sorted(collections.Counter(bools).items()))!=(3, [(False, 1), (True, 2)]): p.append("boolean-literal inventory")
 if re.search(r"\bboolean-literal\b",md): p.append("md boolean-literal anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\nzz=True\n",md))
  self.assertTrue(problems(src,md+"\nboolean-literal\n"))
if __name__=="__main__": unittest.main()
