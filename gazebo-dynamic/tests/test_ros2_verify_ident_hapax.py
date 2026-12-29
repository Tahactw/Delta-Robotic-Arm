import ast,collections,os,unittest
# Distinct case-sensitively as written; hapax = frequency exactly 1.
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
 freq=collections.Counter(ids)
 hapax=sorted(i for i,c in freq.items() if c==1); dis=sorted(i for i,c in freq.items() if c==2)
 rep=[i for i,c in freq.items() if c>=2]; mx=max(freq.values())
 return (len(ids),len(freq),len(hapax),len(hapax),hapax,len(dis),dis,len(rep),sum(freq[i] for i in rep),
  len(ids)-len(hapax),mx,sorted(i for i,c in freq.items() if c==mx),
  sorted(collections.Counter(freq.values()).items()))
def problems(src_text,md_texts):
 p=[]
 if inventory(src_text)!=(356, 100, 32, 32, ['ArgumentParser', 'JSONDecodeError', 'OSError', 'TemporaryDirectory', '__doc__', '__file__', '__name__', 'action', 'any', 'argparse', 'copyfile', 'default', 'description', 'endswith', 'exc', 'exist_ok', 'exit', 'get', 'loads', 'mkdir', 'parent', 'parse_args', 'relative_to', 'resolve', 'rglob', 'startswith', 'suffix', 'sys', 'tempfile', 'type', 'unlink', 'write_text'], 23, ['ROS2_ARTIFACT_NAMES', 'ROS2_ARTIFACT_SUFFIXES', 'add_argument', 'cases', 'contract', 'copytree', 'encoding', 'error', 'expect_error', 'help', 'int', 'is_file', 'json', 'lower', 'parents', 'parts', 'plugin', 'run_sh', 'search', 'systems', 'text', 'tuple', 'warning'], 68, 324, 324, 23, ['errors'], [(1, 32), (2, 23), (3, 14), (4, 10), (5, 7), (6, 1), (7, 2), (8, 2), (9, 2), (11, 1), (13, 2), (15, 1), (16, 2), (23, 1)]): p.append("identifier-hapax inventory")
 if any("identifier-hapax" in t for t in md_texts): p.append("md identifier-hapax anchor divergence")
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
  self.assertTrue(problems(src+"\nzz=1\n",[]))
  self.assertTrue(problems(src,["identifier-hapax"]))
if __name__=="__main__": unittest.main()
