import ast,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
NODE=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/bridge_node.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def consts(text):
 out=[]
 for n in ast.parse(text).body:
  if isinstance(n,ast.Assign):
   for t in n.targets:
    if isinstance(t,ast.Name): out.append(t.id)
    elif isinstance(t,ast.Tuple): out+=[e.id for e in t.elts if isinstance(e,ast.Name)]
  elif isinstance(n,ast.AnnAssign) and isinstance(n.target,ast.Name): out.append(n.target.id)
 return out
def problems(node_text,md):
 p=[]
 if consts(node_text)!=[]: p.append("constant inventory")
 if re.search(r"\b[A-Z][A-Z0-9_]{2,}\b",md) and "CONSTANT" in md: p.append("md constant anchor")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(NODE).read(),open(MD).read()),[])
 def test_mutations(self):
  node,md=open(NODE).read(),open(MD).read()
  self.assertTrue(problems("MAX_X = 1\n"+node,md))
  self.assertTrue(problems(node,md+"\nCONSTANT MAX_X\n"))
if __name__=="__main__": unittest.main()
