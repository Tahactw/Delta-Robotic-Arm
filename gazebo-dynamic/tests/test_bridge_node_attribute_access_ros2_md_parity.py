import ast,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/bridge_node.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def root(e):
 while isinstance(e,(ast.Attribute,ast.Subscript,ast.Call)): e=e.value if isinstance(e,(ast.Attribute,ast.Subscript)) else e.func
 return ast.unparse(e)
def problems(src_text,md):
 p=[]; attrs=[n for n in ast.walk(ast.parse(src_text)) if isinstance(n,ast.Attribute)]
 inv=(len(attrs),sorted(set(root(n) for n in attrs)))
 if inv!=(72, ['gz', 'm', 'msg', 'node', 'rclpy', 'self', 'super']): p.append("attribute-access inventory")
 if re.search(r"\battribute-access\b",md): p.append("md attribute-access anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\nzz.attr\n",md))
  self.assertTrue(problems(src,md+"\nattribute-access\n"))
if __name__=="__main__": unittest.main()
