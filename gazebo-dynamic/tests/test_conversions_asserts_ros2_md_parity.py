import ast,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/conversions.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def roots(text):
 out=[]
 for n in ast.walk(ast.parse(text)):
  if isinstance(n,ast.Assert):
   e=n.test
   while isinstance(e,(ast.BoolOp,ast.UnaryOp,ast.Compare,ast.BinOp)):
    e=e.values[0] if isinstance(e,ast.BoolOp) else e.operand if isinstance(e,ast.UnaryOp) else e.left
   out.append(ast.unparse(e))
 return out
def problems(src_text,md):
 p=[]
 if roots(src_text)!=[]: p.append("assert inventory")
 if re.search(r"\bassert\b",md): p.append("md assert anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\nassert True\n",md))
  self.assertTrue(problems(src,md+"\nassert True\n"))
if __name__=="__main__": unittest.main()
