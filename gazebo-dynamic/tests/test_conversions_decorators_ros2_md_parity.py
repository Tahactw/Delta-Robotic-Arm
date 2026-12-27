import ast,os,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/conversions.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def decorators(text):
 return [(n.name,[ast.unparse(d) for d in n.decorator_list]) for n in ast.walk(ast.parse(text)) if isinstance(n,(ast.FunctionDef,ast.AsyncFunctionDef,ast.ClassDef)) and n.decorator_list]
def problems(src_text,md):
 p=[]
 if decorators(src_text)!=[]: p.append("decorator inventory")
 if "decorator" in md.lower() or "@" in md: p.append("md decorator anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems("@extra\ndef extra():\n    pass\n"+src,md))
  self.assertTrue(problems(src,md+"\n@extra decorator\n"))
if __name__=="__main__": unittest.main()
