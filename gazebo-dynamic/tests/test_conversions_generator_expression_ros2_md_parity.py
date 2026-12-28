import ast,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/conversions.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(src_text,md):
 p=[]; gens=[n for n in ast.walk(ast.parse(src_text)) if isinstance(n,ast.GeneratorExp)]
 if (len(gens),sorted(ast.unparse(g.elt) for g in gens))!=(1, ["ord(c) < 32 or ord(c) == 127 or c in ',\\n\\r'"]): p.append("generator-expression inventory")
 if re.search(r"\bgenerator-expression\b",md): p.append("md generator-expression anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\nzz=(x for x in [1])\n",md))
  self.assertTrue(problems(src,md+"\ngenerator-expression\n"))
if __name__=="__main__": unittest.main()
