import ast,collections,os,re,unittest
# Vowels are exactly aeiouAEIOU; y is not a vowel.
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
 def runs(i): return re.findall(r"[aeiouAEIOU]+",i)
 cl=[i for i in ids if any(len(r)>=2 for r in runs(i))]
 clusters=[r for i in ids for r in runs(i) if len(r)>=2]
 return (len(ids),len(set(ids)),len(cl),len(set(cl)),sorted(set(cl)),len(clusters),
  max((len(r) for i in ids for r in runs(i)),default=0),len(ids)-len(cl),
  sorted(collections.Counter(max((len(r) for r in runs(i)),default=0) for i in ids).items()),
  sorted(collections.Counter(clusters).items()))
def problems(src_text,md_texts):
 p=[]
 if inventory(src_text)!=(356, 100, 60, 15, ['JSONDecodeError', 'REQUIRED', 'action', 'bool', 'copytree', 'default', 'description', 'failures', 'loads', 'main', 'needle', 'read', 'read_text', 'root', 'search'], 60, 2, 296, [(0, 33), (1, 263), (2, 60)], [('UI', 11), ('ai', 10), ('au', 1), ('eE', 1), ('ea', 11), ('ee', 5), ('io', 2), ('oa', 1), ('oo', 18)]): p.append("identifier-vowel-cluster inventory")
 if any("identifier-vowel-cluster" in t for t in md_texts): p.append("md identifier-vowel-cluster anchor divergence")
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
  self.assertTrue(problems(src+"\naei=1\n",[]))
  self.assertTrue(problems(src,["identifier-vowel-cluster"]))
if __name__=="__main__": unittest.main()
