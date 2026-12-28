import ast,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2_VERIFY.md")
def problems(src_text,md):
 p=[]; docs=[]
 for n in ast.walk(ast.parse(src_text)):
  if isinstance(n,(ast.Module,ast.ClassDef,ast.FunctionDef,ast.AsyncFunctionDef)) and ast.get_docstring(n) is not None:
   docs.append((type(n).__name__,getattr(n,"name","<module>")))
 if (len(docs),sorted(docs))!=(3, [('FunctionDef', 'check'), ('FunctionDef', 'self_test'), ('Module', '<module>')]): p.append("docstring inventory")
 if re.search(r"\bdocstring\b",md): p.append("md docstring anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\ndef zz():\n 'x'\n",md))
  self.assertTrue(problems(src,md+"\ndocstring\n"))
if __name__=="__main__": unittest.main()
