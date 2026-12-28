import ast,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/bridge_node.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(src_text,md):
 p=[]; trys=[n for n in ast.walk(ast.parse(src_text)) if isinstance(n,(ast.Try,ast.TryStar))]
 handlers=[ast.unparse(h.type) if h.type else "bare" for n in trys for h in n.handlers]
 if (len(trys),sorted(handlers))!=(6, ['ValueError', 'ValueError', 'ValueError', 'ValueError', 'ValueError']): p.append("try-statement inventory")
 if re.search(r"\btry-statement\b",md): p.append("md try-statement anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\ntry:\n pass\nexcept Exception:\n pass\n",md))
  self.assertTrue(problems(src,md+"\ntry-statement\n"))
if __name__=="__main__": unittest.main()
