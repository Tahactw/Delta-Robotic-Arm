import ast,os,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
CONV=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/conversions.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(conv_text,md):
 p=[]; types=[]
 for n in ast.walk(ast.parse(conv_text)):
  if isinstance(n,ast.Raise):
   types.append(n.exc.func.id if isinstance(n.exc,ast.Call) and isinstance(n.exc.func,ast.Name) else "bare/other")
 if types!=["ValueError"]*15: p.append("raised inventory")
 # Divergence: ValueError is raised but never anchored in ROS2.md.
 if "ValueError" in md: p.append("md exception anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(CONV).read(),open(MD).read()),[])
 def test_mutations(self):
  conv,md=open(CONV).read(),open(MD).read()
  self.assertTrue(problems(conv.replace('raise ValueError(f"joint command must be a sequence','raise TypeError(f"joint command must be a sequence'),md))
  self.assertTrue(problems(conv,md+"\nValueError\n"))
if __name__=="__main__": unittest.main()
