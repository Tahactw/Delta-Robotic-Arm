import ast,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/conversions.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def root(e):
 while isinstance(e,(ast.Attribute,ast.Subscript,ast.Call)): e=e.value if isinstance(e,(ast.Attribute,ast.Subscript)) else e.func
 return ast.unparse(e)
def problems(src_text,md):
 p=[]; dels=[n for n in ast.walk(ast.parse(src_text)) if isinstance(n,ast.Delete)]
 inv=(len(dels),sorted(set(root(t) for n in dels for t in n.targets)))
 if inv!=(0, []): p.append("del-statement inventory")
 if re.search(r"\bdel-statement\b",md): p.append("md del-statement anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\nzz=1\ndel zz\n",md))
  self.assertTrue(problems(src,md+"\ndel-statement\n"))
if __name__=="__main__": unittest.main()
