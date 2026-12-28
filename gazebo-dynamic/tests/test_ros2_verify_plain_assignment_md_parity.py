import ast,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2_VERIFY.md")
def problems(src_text,md):
 p=[]; assigns=[n for n in ast.walk(ast.parse(src_text)) if isinstance(n,ast.Assign)]
 if (len(assigns),sorted(ast.unparse(t) for n in assigns for t in n.targets))!=(31, ['(errors, _)', '(errors, _)', '(errors, _)', '(errors, warnings)', 'EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'REQUIRED', 'ROS2_ARTIFACT_NAMES', 'ROS2_ARTIFACT_SUFFIXES', 'args', 'base', 'contract', 'documented', 'dst', 'failures', 'main', 'missing', 'ok', 'ok', 'ok', 'parser', 'plugin', 'published', 'rel', 'run_sh', 'sdf', 'subscribed', 'systems', 'target', 'text', 'work']): p.append("plain-assignment inventory")
 if re.search(r"\bplain-assignment\b",md): p.append("md plain-assignment anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\nzz=1\n",md))
  self.assertTrue(problems(src,md+"\nplain-assignment\n"))
if __name__=="__main__": unittest.main()
