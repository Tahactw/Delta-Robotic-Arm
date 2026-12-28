import ast,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/conversions.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(src_text,md):
 p=[]; nones=[n for n in ast.walk(ast.parse(src_text)) if isinstance(n,ast.Constant) and n.value is None]
 if len(nones)!=0: p.append("none-literal inventory")
 if re.search(r"\bnone-literal\b",md): p.append("md none-literal anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\nzz=None\n",md))
  self.assertTrue(problems(src,md+"\nnone-literal\n"))
if __name__=="__main__": unittest.main()
