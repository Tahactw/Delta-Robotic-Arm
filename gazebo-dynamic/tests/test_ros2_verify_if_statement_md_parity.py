import ast,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2_VERIFY.md")
def root(e):
 while isinstance(e,(ast.Attribute,ast.Subscript,ast.Call)): e=e.value if isinstance(e,(ast.Attribute,ast.Subscript)) else e.func
 return ast.unparse(e)
def problems(src_text,md):
 p=[]; ifs=[n for n in ast.walk(ast.parse(src_text)) if isinstance(n,ast.If)]
 inv=(len(ifs),sorted(set(root(n.test) for n in ifs)))
 if inv!=(18, ["'from gz.transport13 import Node' not in main", "'ros2' in sdf.lower() or 'rcl' in sdf.lower()", "__name__ == '__main__'", 'args', 'artifacts', 'documented != EXPECTED_PUBLISH', 'errors', 'not (root / rel).is_file()', "not path.is_file() or '.git' in path.parts or 'results' in path.parts", 'not systems', 'path.name in ROS2_ARTIFACT_NAMES or any((rel.endswith(s) for s in ROS2_ARTIFACT_SUFFIXES))', "path.suffix in {'.py', '.cc', '.cpp', '.hpp', '.h', '.md', '.json', '.sh'}", 'published != EXPECTED_PUBLISH', 'rcl_hits', 're', "re.search('\\\\b(rclpy|rclcpp)\\\\b', text) and 'ros2_verify' not in rel and ('ROS2_VERIFY' not in rel)", 'subscribed != EXPECTED_SUBSCRIBE']): p.append("if-statement inventory")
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
