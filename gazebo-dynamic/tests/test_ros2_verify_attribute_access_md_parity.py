import ast,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2_VERIFY.md")
def root(e):
 while isinstance(e,(ast.Attribute,ast.Subscript,ast.Call)): e=e.value if isinstance(e,(ast.Attribute,ast.Subscript)) else e.func
 return ast.unparse(e)
def problems(src_text,md):
 p=[]; attrs=[n for n in ast.walk(ast.parse(src_text)) if isinstance(n,ast.Attribute)]
 inv=(len(attrs),sorted(set(root(n) for n in attrs)))
 if inv!=(60, ['Path', 'argparse', 'args', 'artifacts', 'contract', 'dst', 'errors', 'json', 'missing / REQUIRED[2]', 'name', 'needle', 'parser', 'path', 'rcl_hits', 're', 'rel', 'root', 'root / rel', 's', 'sdf', 'shutil', 'sys', 'target', 'tempfile', 'warnings']): p.append("attribute-access inventory")
 if re.search(r"\battribute-access\b",md): p.append("md attribute-access anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\nzz.attr\n",md))
  self.assertTrue(problems(src,md+"\nattribute-access\n"))
if __name__=="__main__": unittest.main()
