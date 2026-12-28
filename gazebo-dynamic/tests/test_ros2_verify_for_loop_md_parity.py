import ast,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2_VERIFY.md")
def roots(t):
 if isinstance(t,ast.Name): return [t.id]
 if isinstance(t,(ast.Tuple,ast.List)): return [r for e in t.elts for r in roots(e)]
 e=t
 while isinstance(e,(ast.Attribute,ast.Subscript,ast.Call)): e=e.value if isinstance(e,(ast.Attribute,ast.Subscript)) else e.func
 return [ast.unparse(e)]
def problems(src_text,md):
 p=[]; fors=[n for n in ast.walk(ast.parse(src_text)) if isinstance(n,(ast.For,ast.AsyncFor))]
 inv=(len(fors),sorted(set(r for n in fors for r in roots(n.target))))
 if inv!=(6, ['error', 'expect_error', 'name', 'needle', 'path', 'rel', 'warning']): p.append("for-loop inventory")
 if re.search(r"\bfor-loop\b",md): p.append("md for-loop anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\nfor zz in []:\n pass\n",md))
  self.assertTrue(problems(src,md+"\nfor-loop\n"))
if __name__=="__main__": unittest.main()
