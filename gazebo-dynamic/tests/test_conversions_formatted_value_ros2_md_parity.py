import ast,collections,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/conversions.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(src_text,md):
 p=[]; fvs=[n for n in ast.walk(ast.parse(src_text)) if isinstance(n,ast.FormattedValue)]
 inv=(len(fvs),sorted(collections.Counter(n.conversion for n in fvs).items()))
 if inv!=(23, [(-1, 14), (114, 9)]): p.append("formatted-value inventory")
 if re.search(r"\bformatted-value\b",md): p.append("md formatted-value anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\nzz=f'{1}'\n",md))
  self.assertTrue(problems(src,md+"\nformatted-value\n"))
if __name__=="__main__": unittest.main()
