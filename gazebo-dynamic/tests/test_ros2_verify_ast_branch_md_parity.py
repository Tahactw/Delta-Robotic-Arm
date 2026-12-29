import ast,collections,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2_VERIFY.md")
def problems(src_text,md):
 p=[]; tree=ast.parse(src_text); branches=[type(n).__name__ for n in ast.walk(tree) if len(list(ast.iter_child_nodes(n)))>1]
 if (len(branches),sorted(collections.Counter(branches).items()))!=(306, [('AnnAssign', 5), ('Assign', 31), ('Attribute', 60), ('AugAssign', 3), ('BinOp', 11), ('BoolOp', 4), ('Call', 79), ('Compare', 14), ('ExceptHandler', 1), ('For', 6), ('FunctionDef', 4), ('GeneratorExp', 1), ('If', 18), ('IfExp', 7), ('JoinedStr', 12), ('List', 2), ('Module', 1), ('Set', 4), ('SetComp', 1), ('Subscript', 20), ('Try', 1), ('Tuple', 12), ('UnaryOp', 4), ('With', 1), ('arguments', 1), ('comprehension', 2), ('withitem', 1)]): p.append("ast-branch inventory")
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
