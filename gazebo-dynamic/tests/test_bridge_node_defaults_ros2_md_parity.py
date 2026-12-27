import ast,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
NODE=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/bridge_node.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def defaults(tree):
 out={}
 for n in ast.walk(tree):
  if isinstance(n,ast.FunctionDef):
   vals=[ast.unparse(d) for d in n.args.defaults]
   vals+=[ast.unparse(d) for d in n.args.kw_defaults if d]
   if vals: out[n.name]=vals
 return out
def problems(node_text,md):
 p=[]
 if defaults(ast.parse(node_text))!={"main":["None"]}: p.append("default inventory")
 if re.search(r"default",md,re.I): p.append("md default anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(NODE).read(),open(MD).read()),[])
 def test_mutations(self):
  node,md=open(NODE).read(),open(MD).read()
  self.assertTrue(problems(node.replace("def main(args=None)","def main(args=[])"),md))
  self.assertTrue(problems(node,md+"\ndefault\n"))
if __name__=="__main__": unittest.main()
