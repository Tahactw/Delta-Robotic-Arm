import ast,collections,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/bridge_node.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(src_text,md):
 p=[]; tree=ast.parse(src_text); branches=[type(n).__name__ for n in ast.walk(tree) if len(list(ast.iter_child_nodes(n)))>1]
 if (len(branches),sorted(collections.Counter(branches).items()))!=(175, [('Assign', 18), ('Attribute', 72), ('Call', 36), ('ClassDef', 1), ('Compare', 1), ('ExceptHandler', 5), ('FunctionDef', 9), ('If', 2), ('ImportFrom', 3), ('JoinedStr', 6), ('Module', 1), ('Subscript', 4), ('Try', 6), ('Tuple', 2), ('UnaryOp', 1), ('arguments', 8)]): p.append("ast-branch inventory")
 if re.search(r"\bast-branch\b",md): p.append("md ast-branch anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\nzz=1\n",md))
  self.assertTrue(problems(src,md+"\nast-branch\n"))
if __name__=="__main__": unittest.main()
