import ast,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2_VERIFY.md")
def problems(src_text,md):
 p=[]; names=[n for n in ast.walk(ast.parse(src_text)) if isinstance(n,ast.Name)]
 if (len(names),sorted(set(n.id for n in names)))!=(276, ['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'OSError', 'Path', 'REQUIRED', 'ROS2_ARTIFACT_NAMES', 'ROS2_ARTIFACT_SUFFIXES', '_', '__doc__', '__file__', '__name__', 'any', 'argparse', 'args', 'artifacts', 'base', 'bool', 'cases', 'check', 'contract', 'documented', 'dst', 'error', 'errors', 'exc', 'expect_error', 'failures', 'int', 'json', 'list', 'main', 'missing', 'name', 'needle', 'ok', 'parser', 'path', 'plugin', 'print', 'published', 'rcl_hits', 're', 'read', 'rel', 'root', 'run_sh', 's', 'sdf', 'self_test', 'set', 'shutil', 'sorted', 'str', 'subscribed', 'sys', 'systems', 'target', 'tempfile', 'text', 'tmp', 'tuple', 'warning', 'warnings', 'work']): p.append("name-reference inventory")
 if re.search(r"\bname-reference\b",md): p.append("md name-reference anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\nzz_name\n",md))
  self.assertTrue(problems(src,md+"\nname-reference\n"))
if __name__=="__main__": unittest.main()
