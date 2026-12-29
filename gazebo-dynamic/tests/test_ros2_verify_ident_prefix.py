import ast,collections,os,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
def inventory(src_text):
 ids=[]
 for node in ast.walk(ast.parse(src_text)):
  if isinstance(node,ast.Name): ids.append(node.id)
  elif isinstance(node,ast.arg): ids.append(node.arg)
  elif isinstance(node,(ast.FunctionDef,ast.AsyncFunctionDef,ast.ClassDef)): ids.append(node.name)
  elif isinstance(node,ast.Attribute): ids.append(node.attr)
  elif isinstance(node,ast.keyword) and node.arg: ids.append(node.arg)
 pref=[i.split("_")[0] for i in ids]; c=collections.Counter(pref)
 return (len(ids),len(set(ids)),len(c),max(c.values()),sum(1 for i in ids if "_" not in i),sorted(c.items()))
def problems(src_text,md_texts):
 p=[]
 if inventory(src_text)!=(356, 100, 94, 23, 315, [('', 6), ('ArgumentParser', 1), ('EXPECTED', 9), ('JSONDecodeError', 1), ('OSError', 1), ('Path', 8), ('REQUIRED', 11), ('ROS2', 4), ('TemporaryDirectory', 1), ('action', 1), ('add', 2), ('any', 1), ('append', 16), ('argparse', 1), ('args', 4), ('artifacts', 4), ('base', 5), ('bool', 3), ('cases', 2), ('check', 5), ('contract', 2), ('copyfile', 1), ('copytree', 2), ('default', 1), ('description', 1), ('documented', 3), ('dst', 3), ('encoding', 2), ('endswith', 1), ('error', 2), ('errors', 23), ('exc', 1), ('exist', 1), ('exit', 1), ('expect', 2), ('failures', 5), ('findall', 3), ('get', 1), ('help', 2), ('int', 2), ('is', 2), ('json', 2), ('list', 7), ('loads', 1), ('lower', 2), ('main', 5), ('missing', 4), ('mkdir', 1), ('name', 4), ('needle', 3), ('ok', 9), ('parent', 1), ('parents', 2), ('parse', 1), ('parser', 4), ('parts', 2), ('path', 8), ('plugin', 2), ('print', 7), ('published', 3), ('rcl', 4), ('re', 5), ('read', 9), ('rel', 16), ('relative', 1), ('replace', 3), ('resolve', 1), ('rglob', 1), ('root', 15), ('run', 2), ('s', 5), ('sdf', 4), ('search', 2), ('self', 3), ('set', 3), ('shutil', 3), ('sorted', 9), ('startswith', 1), ('str', 13), ('subscribed', 3), ('suffix', 1), ('sys', 1), ('systems', 2), ('target', 3), ('tempfile', 1), ('text', 2), ('tmp', 4), ('tuple', 2), ('type', 1), ('unlink', 1), ('warning', 2), ('warnings', 13), ('work', 4), ('write', 1)]): p.append("identifier-prefix inventory")
 if any("identifier-prefix" in t for t in md_texts): p.append("md identifier-prefix anchor divergence")
 return p
def repo_md_texts():
 out=[]
 for dirpath,dirnames,filenames in os.walk(ROOT):
  dirnames[:]=[d for d in dirnames if d!=".git"]
  for f in filenames:
   if f.endswith(".md"):
    with open(os.path.join(dirpath,f),errors="ignore") as fh: out.append(fh.read())
 return out
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),repo_md_texts()),[])
 def test_mutations(self):
  src=open(SRC).read()
  self.assertTrue(problems(src+"\nzz_top=1\n",[]))
  self.assertTrue(problems(src,["identifier-prefix"]))
if __name__=="__main__": unittest.main()
