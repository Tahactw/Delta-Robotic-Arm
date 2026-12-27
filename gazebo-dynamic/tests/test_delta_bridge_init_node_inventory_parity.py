import ast,os,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
INIT=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/__init__.py")
NODE=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/bridge_node.py")
def problems(init_text,node_text):
 p=[]
 # Exact divergence: package __init__ exports nothing; node inventory is main only.
 if init_text.strip()!="": p.append("__init__ not empty")
 if ast.parse(init_text).body!=[]: p.append("__init__ statements")
 defs=[n.name for n in ast.parse(node_text).body if isinstance(n,(ast.FunctionDef,ast.ClassDef))]
 if defs!=["main"]: p.append("node inventory")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(INIT).read(),open(NODE).read()),[])
 def test_mutations(self):
  init,node=open(INIT).read(),open(NODE).read()
  self.assertTrue(problems("from .bridge_node import main\n",node))
  self.assertTrue(problems(init,node.replace("def main(","def run(")))
if __name__=="__main__": unittest.main()
