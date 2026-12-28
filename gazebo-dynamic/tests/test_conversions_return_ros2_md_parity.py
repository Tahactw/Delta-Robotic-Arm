import ast,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/conversions.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def root(e):
 while isinstance(e,(ast.Attribute,ast.Subscript,ast.Call)): e=e.value if isinstance(e,(ast.Attribute,ast.Subscript)) else e.func
 return ast.unparse(e)
def problems(src_text,md):
 p=[]; roots=sorted(set(root(n.value) for n in ast.walk(ast.parse(src_text)) if isinstance(n,ast.Return) and n.value is not None))
 if roots!=['max', 'sanitize_label', 'text', 'tuple', 'v', 'validate_joint_cmd', "{'x': q0, 'y': q1, 'z': q2}"]: p.append("return inventory")
 if re.search(r"\breturn\b",md): p.append("md return anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\ndef zz():\n return zz\n",md))
  self.assertTrue(problems(src,md+"\nreturn\n"))
if __name__=="__main__": unittest.main()
