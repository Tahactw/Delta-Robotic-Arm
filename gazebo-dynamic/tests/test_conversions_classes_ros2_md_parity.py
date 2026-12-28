import ast,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/conversions.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def classes(text):
 return [(n.name,[ast.unparse(b) for b in n.bases]) for n in ast.parse(text).body if isinstance(n,ast.ClassDef)]
def problems(src_text,md):
 p=[]
 if classes(src_text)!=[]: p.append("top-level class inventory")
 if re.search(r"\bclass\b",md): p.append("md class anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems("class Extra(object):\n    pass\n"+src,md))
  self.assertTrue(problems(src,md+"\nclass Extra\n"))
if __name__=="__main__": unittest.main()
