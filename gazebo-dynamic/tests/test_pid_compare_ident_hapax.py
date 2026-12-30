import ast,collections,os,unittest
# Distinct case-sensitively as written; hapax = frequency exactly 1.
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
 freq=collections.Counter(ids)
 hapax=sorted(i for i,c in freq.items() if c==1); dis=sorted(i for i,c in freq.items() if c==2)
 rep=[i for i,c in freq.items() if c>=2]; mx=max(freq.values())
 return (len(ids),len(freq),len(hapax),len(hapax),hapax,len(dis),dis,len(rep),sum(freq[i] for i in rep),
  len(ids)-len(hapax),mx,sorted(i for i,c in freq.items() if c==mx),
  sorted(collections.Counter(freq.values()).items()))
def problems(src_text,md_texts):
 p=[]
 if inventory(src_text)!=(471, 147, 52, 52, ['ArgumentParser', 'DictReader', 'FeedforwardParams', 'TorqueController', '__file__', '__name__', 'action', 'alpha', 'append', 'argparse', 'axhline', 'cap', 'dirname', 'dpi', 'dump', 'dumps', 'effector_mass', 'enumerate', 'exist_ok', 'figsize', 'gravity', 'grid', 'help', 'insert', 'items', 'legend', 'list', 'log', 'ls', 'lw', 'makedirs', 'matplotlib', 'min', 'newline', 'parse_args', 'plt', 'print', 'rod_mass', 'saturation_fraction', 'savefig', 'set_xlabel', 'sharex', 'split', 'step', 'subplots', 'suptitle', 'sys', 'tanh', 'tight_layout', 'upper_arm_inertia', 'use', 'writer'], 32, ['DAMPING', 'FRICTION', 'TORQUE_CAP_NM', 'add_argument', 'band', 'cos', 'csv', 'ff', 'grav', 'grav_actual', 'grav_ff', 'i', 'indent', 'int', 'integral', 'item', 'json', 'l_upper', 'm', 'main', 'parse_gazebo_log', 'payload_mass', 'plot', 'qdd', 'range', 'sel', 'set_title', 'settling', 'sweep', 'upper_arm_com', 'upper_arm_mass', 'writerow'], 95, 419, 419, 18, ['r', 'rows', 'x'], [(1, 52), (2, 32), (3, 23), (4, 12), (5, 4), (6, 8), (7, 3), (8, 4), (9, 4), (12, 1), (15, 1), (18, 3)]): p.append("identifier-hapax inventory")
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
