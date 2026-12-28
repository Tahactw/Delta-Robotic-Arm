import ast,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/conversions.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(src_text,md):
 p=[]; dicts=[n for n in ast.walk(ast.parse(src_text)) if isinstance(n,ast.Dict)]
 if (len(dicts),sorted(len(n.keys) for n in dicts))!=(1, [3]): p.append("dict-literal inventory")
 if re.search(r"\bdict-literal\b",md): p.append("md dict-literal anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\nzz={'a':1}\n",md))
  self.assertTrue(problems(src,md+"\ndict-literal\n"))
if __name__=="__main__": unittest.main()
