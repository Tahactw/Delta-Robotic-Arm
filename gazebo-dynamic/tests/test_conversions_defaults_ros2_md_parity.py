import ast,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/conversions.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def defaults(text):
 out=[]
 for n in ast.walk(ast.parse(text)):
  if isinstance(n,(ast.FunctionDef,ast.AsyncFunctionDef)):
   args=n.args.args; defs=n.args.defaults
   for a in args[len(args)-len(defs):] if defs else []: out.append(a.arg)
   for a,d in zip(n.args.kwonlyargs,n.args.kw_defaults):
    if d is not None: out.append(a.arg)
 return out
def problems(src_text,md):
 p=[]
 if defaults(src_text)!=['allow_empty']: p.append("default inventory")
 if re.search(r"\bdefault\b",md): p.append("md default anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\ndef _f(z=1): pass\n",md))
  self.assertTrue(problems(src,md+"\ndefault\n"))
if __name__=="__main__": unittest.main()
