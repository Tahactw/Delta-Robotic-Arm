import ast,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/bridge_node.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def root(e):
 while isinstance(e,(ast.Attribute,ast.Subscript,ast.Call)): e=e.value if isinstance(e,(ast.Attribute,ast.Subscript)) else e.func
 return ast.unparse(e)
def problems(src_text,md):
 p=[]; ifs=[n for n in ast.walk(ast.parse(src_text)) if isinstance(n,ast.If)]
 inv=(len(ifs),sorted(set(root(n.test) for n in ifs)))
 if inv!=(2, ["__name__ == '__main__'", 'not msg.points']): p.append("if-statement inventory")
 if re.search(r"\bif-statement\b",md): p.append("md if-statement anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\nif zz:\n pass\n",md))
  self.assertTrue(problems(src,md+"\nif-statement\n"))
if __name__=="__main__": unittest.main()
