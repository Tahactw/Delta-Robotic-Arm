import io,os,re,tokenize,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2_VERIFY.md")
def problems(src_text,md):
 p=[]; names=[t.string for t in tokenize.generate_tokens(io.StringIO(src_text).readline) if t.type==tokenize.NAME]
 if (len(names),len(set(names)),sorted(set(names)))!=(472, 120, ['ArgumentParser', 'EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'JSONDecodeError', 'OSError', 'Path', 'REQUIRED', 'ROS2_ARTIFACT_NAMES', 'ROS2_ARTIFACT_SUFFIXES', 'TemporaryDirectory', 'True', '_', '__doc__', '__file__', '__future__', '__name__', 'action', 'add_argument', 'and', 'annotations', 'any', 'append', 'argparse', 'args', 'artifacts', 'as', 'base', 'bool', 'cases', 'check', 'continue', 'contract', 'copyfile', 'copytree', 'def', 'default', 'description', 'documented', 'dst', 'else', 'encoding', 'endswith', 'error', 'errors', 'exc', 'except', 'exist_ok', 'exit', 'expect_error', 'failures', 'findall', 'for', 'from', 'get', 'help', 'if', 'import', 'in', 'int', 'is_file', 'json', 'list', 'loads', 'lower', 'main', 'missing', 'mkdir', 'name', 'needle', 'not', 'ok', 'or', 'parent', 'parents', 'parse_args', 'parser', 'parts', 'path', 'pathlib', 'plugin', 'print', 'published', 'rcl_hits', 're', 'read', 'read_text', 'rel', 'relative_to', 'replace', 'resolve', 'return', 'rglob', 'root', 'run_sh', 's', 'sdf', 'search', 'self_test', 'set', 'shutil', 'sorted', 'startswith', 'str', 'subscribed', 'suffix', 'sys', 'systems', 'target', 'tempfile', 'text', 'tmp', 'try', 'tuple', 'type', 'unlink', 'warning', 'warnings', 'with', 'work', 'write_text']): p.append("name-token inventory")
 if re.search(r"\bname-token\b",md): p.append("md name-token anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\nzz_new=1\n",md))
  self.assertTrue(problems(src,md+"\nname-token\n"))
if __name__=="__main__": unittest.main()
