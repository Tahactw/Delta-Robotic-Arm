import ast,collections,os,unittest
# Single-character identifiers count as palindromes.
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/pid_compare.py")
def inventory(src_text):
 ids=[]
 for node in ast.walk(ast.parse(src_text)):
  if isinstance(node,ast.Name): ids.append(node.id)
  elif isinstance(node,ast.arg): ids.append(node.arg)
  elif isinstance(node,(ast.FunctionDef,ast.AsyncFunctionDef,ast.ClassDef)): ids.append(node.name)
  elif isinstance(node,ast.Attribute): ids.append(node.attr)
  elif isinstance(node,ast.keyword) and node.arg: ids.append(node.arg)
 pal=[i for i in ids if i==i[::-1]]
 return (len(ids),len(set(ids)),len(pal),len(set(pal)),sorted(set(pal)),max((len(i) for i in pal),default=0),len(ids)-len(pal),sorted(collections.Counter(len(i) for i in pal).items()))
def problems(src_text,md_texts):
 p=[]
 if inventory(src_text)!=(471, 147, 119, 18, ['_', 'c', 'e', 'f', 'ff', 'i', 'k', 'm', 'p', 'q', 'qq', 'r', 'ss', 'stats', 'sys', 't', 'w', 'x'], 5, 352, [(1, 105), (2, 9), (3, 1), (5, 4)]): p.append("identifier-palindrome inventory")
 if any("identifier-palindrome" in t for t in md_texts): p.append("md identifier-palindrome anchor divergence")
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
  self.assertTrue(problems(src,["identifier-palindrome"]))
if __name__=="__main__": unittest.main()
