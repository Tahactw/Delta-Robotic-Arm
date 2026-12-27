import ast,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2_VERIFY.md")
def problems(src_text,md):
 p=[]; targets=[ast.unparse(g.target) for n in ast.walk(ast.parse(src_text)) if isinstance(n,(ast.ListComp,ast.SetComp,ast.DictComp,ast.GeneratorExp)) for g in n.generators]
 if targets!=['s', 's']: p.append("comprehension inventory")
 if re.search(r"\bcomprehension\b",md): p.append("md comprehension anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\n_=[z for z in ()]\n",md))
  self.assertTrue(problems(src,md+"\ncomprehension\n"))
if __name__=="__main__": unittest.main()
