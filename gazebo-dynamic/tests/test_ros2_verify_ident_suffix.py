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
 suf=[i.rsplit("_",1)[-1] for i in ids]; c=collections.Counter(suf)
 return (len(ids),len(set(ids)),len(c),max(c.values()),sum(1 for i in ids if "_" not in i),sorted(c.items()))
def problems(src_text,md_texts):
 p=[]
 if inventory(src_text)!=(356, 100, 92, 23, 315, [('', 6), ('ArgumentParser', 1), ('JSONDecodeError', 1), ('NAMES', 2), ('OSError', 1), ('PUBLISH', 5), ('Path', 8), ('REQUIRED', 11), ('SUBSCRIBE', 4), ('SUFFIXES', 2), ('TemporaryDirectory', 1), ('action', 1), ('any', 1), ('append', 16), ('argparse', 1), ('args', 5), ('argument', 2), ('artifacts', 4), ('base', 5), ('bool', 3), ('cases', 2), ('check', 5), ('contract', 2), ('copyfile', 1), ('copytree', 2), ('default', 1), ('description', 1), ('documented', 3), ('dst', 3), ('encoding', 2), ('endswith', 1), ('error', 4), ('errors', 23), ('exc', 1), ('exit', 1), ('failures', 5), ('file', 2), ('findall', 3), ('get', 1), ('help', 2), ('hits', 4), ('int', 2), ('json', 2), ('list', 7), ('loads', 1), ('lower', 2), ('main', 5), ('missing', 4), ('mkdir', 1), ('name', 4), ('needle', 3), ('ok', 10), ('parent', 1), ('parents', 2), ('parser', 4), ('parts', 2), ('path', 8), ('plugin', 2), ('print', 7), ('published', 3), ('re', 5), ('read', 6), ('rel', 16), ('replace', 3), ('resolve', 1), ('rglob', 1), ('root', 15), ('s', 5), ('sdf', 4), ('search', 2), ('set', 3), ('sh', 2), ('shutil', 3), ('sorted', 9), ('startswith', 1), ('str', 13), ('subscribed', 3), ('suffix', 1), ('sys', 1), ('systems', 2), ('target', 3), ('tempfile', 1), ('test', 3), ('text', 6), ('tmp', 4), ('to', 1), ('tuple', 2), ('type', 1), ('unlink', 1), ('warning', 2), ('warnings', 13), ('work', 4)]): p.append("identifier-suffix inventory")
 if any("identifier-suffix" in t for t in md_texts): p.append("md identifier-suffix anchor divergence")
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
  self.assertTrue(problems(src+"\ntop_zz=1\n",[]))
  self.assertTrue(problems(src,["identifier-suffix"]))
if __name__=="__main__": unittest.main()
