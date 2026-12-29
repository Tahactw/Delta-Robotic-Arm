import ast,collections,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/bridge_node.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(src_text,md):
 p=[]; tree=ast.parse(src_text); edges=[(type(pn).__name__,type(c).__name__) for pn in ast.walk(tree) for c in ast.iter_child_nodes(pn)]
 if (len(edges),sorted(collections.Counter(edges).items()))!=(620, [(('Assign', 'Attribute'), 9), (('Assign', 'Call'), 17), (('Assign', 'Name'), 8), (('Assign', 'Tuple'), 2), (('Attribute', 'Attribute'), 5), (('Attribute', 'Call'), 9), (('Attribute', 'Load'), 60), (('Attribute', 'Name'), 57), (('Attribute', 'Store'), 12), (('Attribute', 'Subscript'), 1), (('Call', 'Attribute'), 52), (('Call', 'Call'), 2), (('Call', 'Constant'), 19), (('Call', 'JoinedStr'), 6), (('Call', 'Name'), 35), (('Call', 'keyword'), 1), (('ClassDef', 'FunctionDef'), 8), (('ClassDef', 'Name'), 1), (('Compare', 'Constant'), 1), (('Compare', 'Eq'), 1), (('Compare', 'Name'), 1), (('ExceptHandler', 'Expr'), 5), (('ExceptHandler', 'Name'), 5), (('Expr', 'Call'), 27), (('Expr', 'Constant'), 1), (('FormattedValue', 'Attribute'), 1), (('FormattedValue', 'Name'), 5), (('FunctionDef', 'Assign'), 12), (('FunctionDef', 'ClassDef'), 1), (('FunctionDef', 'Expr'), 12), (('FunctionDef', 'If'), 1), (('FunctionDef', 'Import'), 1), (('FunctionDef', 'ImportFrom'), 8), (('FunctionDef', 'Try'), 6), (('FunctionDef', 'arguments'), 9), (('If', 'Compare'), 1), (('If', 'Expr'), 2), (('If', 'Return'), 1), (('If', 'UnaryOp'), 1), (('Import', 'alias'), 1), (('ImportFrom', 'alias'), 21), (('JoinedStr', 'Constant'), 6), (('JoinedStr', 'FormattedValue'), 6), (('Module', 'Expr'), 1), (('Module', 'FunctionDef'), 1), (('Module', 'If'), 1), (('Module', 'ImportFrom'), 2), (('Name', 'Load'), 108), (('Name', 'Store'), 8), (('Subscript', 'Attribute'), 1), (('Subscript', 'Constant'), 4), (('Subscript', 'Load'), 4), (('Subscript', 'Name'), 3), (('Try', 'Assign'), 6), (('Try', 'ExceptHandler'), 5), (('Try', 'Expr'), 8), (('Tuple', 'Attribute'), 3), (('Tuple', 'Load'), 1), (('Tuple', 'Store'), 1), (('Tuple', 'Subscript'), 3), (('UnaryOp', 'Attribute'), 1), (('UnaryOp', 'Not'), 1), (('arguments', 'Constant'), 1), (('arguments', 'arg'), 16), (('keyword', 'Name'), 1)]): p.append("ast-edge inventory")
 if re.search(r"\bast-edge\b",md): p.append("md ast-edge anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\nzz=1\n",md))
  self.assertTrue(problems(src,md+"\nast-edge\n"))
if __name__=="__main__": unittest.main()
