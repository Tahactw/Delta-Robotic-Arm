import ast,collections,os,re,unittest
# Vowels are exactly aeiouAEIOU; y is not a vowel.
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
 def runs(i): return re.findall(r"[aeiouAEIOU]+",i)
 cl=[i for i in ids if any(len(r)>=2 for r in runs(i))]
 clusters=[r for i in ids for r in runs(i) if len(r)>=2]
 return (len(ids),len(set(ids)),len(cl),len(set(cl)),sorted(set(cl)),len(clusters),
  max((len(r) for i in ids for r in runs(i)),default=0),len(ids)-len(cl),
  sorted(collections.Counter(max((len(r) for r in runs(i)),default=0) for i in ids).items()),
  sorted(collections.Counter(clusters).items()))
def problems(src_text,md_texts):
 p=[]
 if inventory(src_text)!=(471, 147, 72, 25, ['DictReader', 'FRICTION', 'FeedforwardParams', 'TORQUE_CAP_NM', 'TorqueController', 'action', 'default', 'float', 'grav_actual', 'inertia', 'join', 'main', 'out', 'out_dir', 'payload', 'payload_kg', 'payload_mass', 'plant_coeffs', 'saturation_fraction', 'series', 'sweep', 'tau', 'taus', 'tight_layout', 'upper_arm_inertia'], 73, 2, 399, [(0, 139), (1, 260), (2, 72)], [('IO', 2), ('UE', 2), ('ai', 2), ('au', 15), ('ea', 1), ('ee', 3), ('ia', 5), ('ie', 3), ('io', 3), ('oa', 20), ('oe', 3), ('oi', 3), ('ou', 8), ('ua', 2), ('ue', 1)]): p.append("identifier-vowel-cluster inventory")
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
