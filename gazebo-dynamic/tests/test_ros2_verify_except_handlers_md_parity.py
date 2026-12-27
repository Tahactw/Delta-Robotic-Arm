import ast,os,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
PY=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2_VERIFY.md")
def problems(py_text,md):
 p=[]; handlers=[ast.unparse(n.type) if n.type else None for n in ast.walk(ast.parse(py_text)) if isinstance(n,ast.ExceptHandler)]
 if handlers!=["(OSError, json.JSONDecodeError)"]: p.append("handler inventory")
 if "OSError" in md or "JSONDecodeError" in md or "except" in md.lower(): p.append("md exception anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(PY).read(),open(MD).read()),[])
 def test_mutations(self):
  py,md=open(PY).read(),open(MD).read()
  self.assertTrue(problems(py.replace("except (OSError, json.JSONDecodeError)","except Exception"),md))
  self.assertTrue(problems(py,md+"\nOSError\n"))
if __name__=="__main__": unittest.main()
