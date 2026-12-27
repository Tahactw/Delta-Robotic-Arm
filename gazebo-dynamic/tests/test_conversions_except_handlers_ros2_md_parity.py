import ast,os,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
CONV=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/conversions.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(conv_text,md):
 p=[]; handlers=[ast.unparse(n.type) if n.type else None for n in ast.walk(ast.parse(conv_text)) if isinstance(n,ast.ExceptHandler)]
 if handlers!=["TypeError"]: p.append("handler inventory")
 if "TypeError" in md or "except" in md.lower(): p.append("md exception anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(CONV).read(),open(MD).read()),[])
 def test_mutations(self):
  conv,md=open(CONV).read(),open(MD).read()
  self.assertTrue(problems(conv.replace("except TypeError","except Exception"),md))
  self.assertTrue(problems(conv,md+"\nTypeError\n"))
if __name__=="__main__": unittest.main()
