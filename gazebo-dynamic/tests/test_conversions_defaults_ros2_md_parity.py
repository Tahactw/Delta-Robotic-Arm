import ast,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
CONV=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/conversions.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(conv_text,md):
 p=[]; out={}
 for n in ast.walk(ast.parse(conv_text)):
  if isinstance(n,ast.FunctionDef):
   vals=[ast.unparse(d) for d in n.args.defaults]
   vals+=[f"{a.arg}={ast.unparse(d)}" for a,d in zip(n.args.kwonlyargs,n.args.kw_defaults) if d]
   if vals: out[n.name]=vals
 if out!={"sanitize_label":["allow_empty=True"]}: p.append("default inventory")
 if re.search(r"default|allow_empty",md,re.I): p.append("md default anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(CONV).read(),open(MD).read()),[])
 def test_mutations(self):
  conv,md=open(CONV).read(),open(MD).read()
  self.assertTrue(problems(conv.replace("allow_empty=True","allow_empty=False"),md))
  self.assertTrue(problems(conv,md+"\nallow_empty\n"))
if __name__=="__main__": unittest.main()
