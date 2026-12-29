import ast,collections,os,unittest
# Signature = sorted ASCII letters lowercased; digits and _ excluded.
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/preflight.py")
def inventory(src_text):
 ids=[]
 for node in ast.walk(ast.parse(src_text)):
  if isinstance(node,ast.Name): ids.append(node.id)
  elif isinstance(node,ast.arg): ids.append(node.arg)
  elif isinstance(node,(ast.FunctionDef,ast.AsyncFunctionDef,ast.ClassDef)): ids.append(node.name)
  elif isinstance(node,ast.Attribute): ids.append(node.attr)
  elif isinstance(node,ast.keyword) and node.arg: ids.append(node.arg)
 def sig(i): return "".join(sorted(c.lower() for c in i if c.isascii() and c.isalpha()))
 groups=collections.defaultdict(set)
 for i in set(ids): groups[sig(i)].add(i)
 ana={s:sorted(v) for s,v in groups.items() if len(v)>=2}
 ana_ids=set(i for v in ana.values() for i in v)
 occ=sum(1 for i in ids if i in ana_ids)
 return (len(ids),len(set(ids)),occ,len(ana_ids),sorted(ana_ids),len(ana),
  max((len(v) for v in ana.values()),default=0),len(ids)-occ,
  sorted(collections.Counter(len(ana[sig(i)]) if i in ana_ids else 0 for i in ids).items()),
  sorted(ana.items()))
def problems(src_text,md_texts):
 p=[]
 if inventory(src_text)!=(718, 173, 81, 8, ['Check', 'Path', '__file__', '__name__', 'check', 'file', 'name', 'path'], 4, 2, 637, [(0, 637), (2, 81)], [('aemn', ['__name__', 'name']), ('ahpt', ['Path', 'path']), ('ccehk', ['Check', 'check']), ('efil', ['__file__', 'file'])]): p.append("identifier-anagram inventory")
 if any("identifier-anagram" in t for t in md_texts): p.append("md identifier-anagram anchor divergence")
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
  self.assertTrue(problems(src,["identifier-anagram"]))
if __name__=="__main__": unittest.main()
