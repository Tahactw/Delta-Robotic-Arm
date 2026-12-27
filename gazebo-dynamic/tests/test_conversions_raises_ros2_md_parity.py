import ast,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/conversions.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(src_text,md):
 p=[]; raises=[ast.unparse(n.exc.func) if isinstance(n.exc,ast.Call) else ast.unparse(n.exc) if n.exc else None for n in ast.walk(ast.parse(src_text)) if isinstance(n,ast.Raise)]
 if raises!=['ValueError', 'ValueError', 'ValueError', 'ValueError', 'ValueError', 'ValueError', 'ValueError', 'ValueError', 'ValueError', 'ValueError', 'ValueError', 'ValueError', 'ValueError', 'ValueError', 'ValueError']: p.append("raise inventory")
 if re.search(r"\braise\b",md): p.append("md raise anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\nraise RuntimeError\n",md))
  self.assertTrue(problems(src,md+"\nraise\n"))
if __name__=="__main__": unittest.main()
