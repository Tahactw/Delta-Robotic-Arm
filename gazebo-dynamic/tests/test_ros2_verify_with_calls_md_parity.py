import ast,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2_VERIFY.md")
def problems(src_text,md):
 p=[]; calls=[ast.unparse(i.context_expr) for n in ast.walk(ast.parse(src_text)) if isinstance(n,(ast.With,ast.AsyncWith)) for i in n.items]
 if calls!=['tempfile.TemporaryDirectory()']: p.append("with inventory")
 if re.search(r"\bwith\b",md): p.append("md with anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\nwith open('x'): pass\n",md))
  self.assertTrue(problems(src,md+"\nwith lock\n"))
if __name__=="__main__": unittest.main()
