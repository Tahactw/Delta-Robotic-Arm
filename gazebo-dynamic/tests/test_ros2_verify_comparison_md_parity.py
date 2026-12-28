import ast,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2_VERIFY.md")
def root(e):
 while isinstance(e,(ast.Attribute,ast.Subscript,ast.Call)): e=e.value if isinstance(e,(ast.Attribute,ast.Subscript)) else e.func
 return ast.unparse(e)
def problems(src_text,md):
 p=[]; roots=sorted(set(root(v) for n in ast.walk(ast.parse(src_text)) if isinstance(n,ast.Compare) for v in [n.left]+n.comparators))
 if roots!=["'.git'", "'ROS2_VERIFY'", "'__main__'", "'from gz.transport13 import Node'", "'rcl'", "'results'", "'ros2'", "'ros2_verify'", 'EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'ROS2_ARTIFACT_NAMES', '__name__', 'bool', 'documented', 'expect_error', 'main', 'path', 'published', 'rel', 'sdf', 'subscribed', "{'.py', '.cc', '.cpp', '.hpp', '.h', '.md', '.json', '.sh'}"]: p.append("comparison inventory")
 if re.search(r"\bcomparison\b",md): p.append("md comparison anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\n_=zz==zz\n",md))
  self.assertTrue(problems(src,md+"\ncomparison\n"))
if __name__=="__main__": unittest.main()
