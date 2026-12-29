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
 grams=[]
 for i in ids: grams += [i[j:j+3] for j in range(len(i)-2)]
 c=collections.Counter(grams)
 per_occ=collections.Counter(max(len(i)-2,0) for i in ids)
 per_dist=collections.Counter(max(len(i)-2,0) for i in set(ids))
 short=[i for i in ids if len(i)<3]
 return (len(ids),len(set(ids)),len(grams),len(c),max(c.values()) if c else 0,len(short),len(set(short)),sorted(per_occ.items()),sorted(per_dist.items()))
def problems(src_text,md_texts):
 p=[]
 if inventory(src_text)!=(344, 93, 1363, 338, 27, 22, 4, [(0, 22), (1, 49), (2, 74), (3, 25), (4, 68), (5, 20), (6, 43), (7, 13), (8, 9), (9, 1), (10, 4), (12, 1), (13, 1), (14, 5), (16, 5), (17, 2), (20, 2)], [(0, 4), (1, 11), (2, 14), (3, 10), (4, 13), (5, 10), (6, 12), (7, 4), (8, 5), (9, 1), (10, 2), (12, 1), (13, 1), (14, 1), (16, 2), (17, 1), (20, 1)]): p.append("identifier-trigram inventory")
 if any("identifier-trigram" in t for t in md_texts): p.append("md identifier-trigram anchor divergence")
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
  self.assertTrue(problems(src+"\nzzzz=1\n",[]))
  self.assertTrue(problems(src,["identifier-trigram"]))
if __name__=="__main__": unittest.main()
