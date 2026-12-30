import ast,collections,os,re,unittest
# Adjacent equal alphabetic characters only, case-sensitive; digits/underscores do not count.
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
 def pairs(i): return [i[j] for j in range(len(i)-1) if i[j]==i[j+1] and i[j].isalpha()]
 dbl=[i for i in ids if pairs(i)]
 runs=[len(m.group(0)) for i in ids for m in re.finditer(r"([A-Za-z])\1+",i)]
 return (len(ids),len(set(ids)),len(dbl),len(set(dbl)),sorted(set(dbl)),max(runs,default=0),len(ids)-len(dbl),
  sorted(collections.Counter(len(pairs(i)) for i in ids).items()),
  sorted(collections.Counter(c for i in ids for c in pairs(i)).items()))
def problems(src_text,md_texts):
 p=[]
 if inventory(src_text)!=(471, 147, 39, 20, ['FeedforwardParams', 'TorqueController', 'add_argument', 'append', 'effector_mass', 'err', 'ff', 'grav_ff', 'l_upper', 'payload_mass', 'plant_coeffs', 'qdd', 'qq', 'rod_mass', 'settling', 'ss', 'sweep', 'upper_arm_com', 'upper_arm_inertia', 'upper_arm_mass'], 2, 432, [(0, 432), (1, 36), (2, 3)], [('d', 4), ('e', 3), ('f', 8), ('l', 1), ('p', 8), ('q', 4), ('r', 3), ('s', 9), ('t', 2)]): p.append("identifier-double-letter inventory")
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
