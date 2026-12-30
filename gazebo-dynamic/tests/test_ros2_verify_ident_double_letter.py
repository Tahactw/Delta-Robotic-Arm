import ast,collections,os,re,unittest
# Adjacent equal alphabetic characters only, case-sensitive; digits/underscores do not count.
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
 def pairs(i): return [i[j] for j in range(len(i)-1) if i[j]==i[j+1] and i[j].isalpha()]
 dbl=[i for i in ids if pairs(i)]
 runs=[len(m.group(0)) for i in ids for m in re.finditer(r"([A-Za-z])\1+",i)]
 return (len(ids),len(set(ids)),len(dbl),len(set(dbl)),sorted(set(dbl)),max(runs,default=0),len(ids)-len(dbl),
  sorted(collections.Counter(len(pairs(i)) for i in ids).items()),
  sorted(collections.Counter(c for i in ids for c in pairs(i)).items()))
def problems(src_text,md_texts):
 p=[]
 if inventory(src_text)!=(356, 100, 80, 15, ['JSONDecodeError', 'OSError', 'ROS2_ARTIFACT_SUFFIXES', 'add_argument', 'append', 'bool', 'copytree', 'error', 'errors', 'expect_error', 'findall', 'missing', 'needle', 'root', 'suffix'], 2, 276, [(0, 276), (1, 80)], [('F', 2), ('d', 2), ('e', 5), ('f', 1), ('l', 3), ('o', 18), ('p', 16), ('r', 29), ('s', 4)]): p.append("identifier-double-letter inventory")
 if any("identifier-double-letter" in t for t in md_texts): p.append("md identifier-double-letter anchor divergence")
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
  self.assertTrue(problems(src,["identifier-double-letter"]))
if __name__=="__main__": unittest.main()
