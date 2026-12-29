import ast,collections,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/conversions.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(src_text,md):
 p=[]; tree=ast.parse(src_text); branches=[type(n).__name__ for n in ast.walk(tree) if len(list(ast.iter_child_nodes(n)))>1]
 if (len(branches),sorted(collections.Counter(branches).items()))!=(152, [('Assign', 14), ('Attribute', 4), ('BoolOp', 5), ('Call', 49), ('Compare', 8), ('Dict', 1), ('ExceptHandler', 1), ('For', 1), ('FunctionDef', 8), ('GeneratorExp', 1), ('If', 14), ('JoinedStr', 14), ('ListComp', 1), ('Module', 1), ('Subscript', 1), ('Try', 1), ('Tuple', 10), ('UnaryOp', 14), ('arguments', 2), ('comprehension', 2)]): p.append("ast-branch inventory")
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
