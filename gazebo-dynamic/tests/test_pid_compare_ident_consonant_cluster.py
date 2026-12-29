import ast,collections,os,re,unittest
# Consonants are ASCII letters except aeiouAEIOU; y/Y is a consonant; digits and _ break runs.
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/pid_compare.py")
PAT=r"[bcdfghjklmnpqrstvwxyzBCDFGHJKLMNPQRSTVWXYZ]+"
def inventory(src_text):
 ids=[]
 for node in ast.walk(ast.parse(src_text)):
  if isinstance(node,ast.Name): ids.append(node.id)
  elif isinstance(node,ast.arg): ids.append(node.arg)
  elif isinstance(node,(ast.FunctionDef,ast.AsyncFunctionDef,ast.ClassDef)): ids.append(node.name)
  elif isinstance(node,ast.Attribute): ids.append(node.attr)
  elif isinstance(node,ast.keyword) and node.arg: ids.append(node.arg)
 def runs(i): return re.findall(PAT,i)
 cl=[i for i in ids if any(len(r)>=2 for r in runs(i))]
 clusters=[r for i in ids for r in runs(i) if len(r)>=2]
 return (len(ids),len(set(ids)),len(cl),len(set(cl)),sorted(set(cl)),len(clusters),
  max((len(r) for i in ids for r in runs(i)),default=0),len(ids)-len(cl),
  sorted(collections.Counter(max((len(r) for r in runs(i)),default=0) for i in ids).items()),
  sorted(collections.Counter(clusters).items()))
def problems(src_text,md_texts):
 p=[]
 if inventory(src_text)!=(471, 147, 235, 99, ['ArgumentParser', 'DAMPING', 'DT', 'DictReader', 'FRICTION', 'FeedforwardParams', 'INTEGRAL_CLAMP', 'KD', 'KP', 'Q_START', 'Q_STEP', 'TORQUE_CAP_NM', 'T_END', 'TorqueController', 'abs', 'action', 'add_argument', 'alpha', 'append', 'argparse', 'args', 'axhline', 'band', 'bench', 'csv', 'ctl', 'default', 'dirname', 'dpi', 'dump', 'dumps', 'effector_mass', 'err', 'exist_ok', 'ff', 'figsize', 'float', 'grav', 'grav_actual', 'grav_ff', 'gravity', 'grid', 'help', 'indent', 'inertia', 'insert', 'int', 'integral', 'items', 'json', 'l_upper', 'legend', 'list', 'ls', 'lw', 'makedirs', 'math', 'matplotlib', 'newline', 'parse_args', 'parse_gazebo_log', 'path', 'payload', 'payload_kg', 'payload_mass', 'plant_coeffs', 'plot', 'plt', 'print', 'qd', 'qdd', 'qdes', 'qq', 'range', 'rod_mass', 'rows', 'run_step', 'saturation_fraction', 'set_title', 'set_xlabel', 'settling', 'sharex', 'split', 'sqrt', 'ss', 'stats', 'step', 'subplots', 'suptitle', 'sweep', 'sys', 'tanh', 'tight_layout', 'track', 'upper_arm_com', 'upper_arm_inertia', 'upper_arm_mass', 'writer', 'writerow'], 316, 4, 236, [(0, 24), (1, 212), (2, 193), (3, 39), (4, 3)], [('CL', 3), ('CT', 2), ('DT', 6), ('FR', 2), ('GR', 3), ('KD', 3), ('KP', 3), ('MP', 5), ('ND', 3), ('NG', 2), ('NM', 2), ('NT', 3), ('RQ', 2), ('RT', 4), ('ST', 9), ('bpl', 1), ('bs', 3), ('ck', 4), ('csv', 2), ('ct', 5), ('ctR', 1), ('ctl', 5), ('dd', 2), ('df', 1), ('dp', 1), ('ff', 5), ('ffs', 3), ('fl', 7), ('fr', 1), ('ght', 1), ('gr', 10), ('gs', 1), ('js', 2), ('kg', 5), ('ll', 1), ('lp', 1), ('lph', 1), ('ls', 1), ('lt', 3), ('lw', 1), ('mp', 1), ('mps', 1), ('ms', 2), ('nch', 4), ('nd', 6), ('ng', 4), ('nh', 1), ('ns', 1), ('nt', 12), ('ntP', 1), ('ntr', 1), ('pl', 5), ('plt', 1), ('pp', 8), ('pr', 1), ('pt', 1), ('qd', 9), ('qdd', 2), ('qq', 4), ('rdP', 1), ('rg', 3), ('rgp', 1), ('rgs', 7), ('rm', 5), ('rn', 1), ('rq', 1), ('rr', 3), ('rs', 6), ('rt', 6), ('rw', 1), ('sh', 1), ('spl', 1), ('sqrt', 3), ('ss', 9), ('st', 10), ('sw', 2), ('sys', 1), ('th', 15), ('tl', 4), ('tpl', 1), ('tr', 4), ('ts', 5), ('ttl', 2), ('ty', 1), ('wl', 1), ('wr', 3), ('ws', 18), ('xhl', 1), ('xl', 1), ('yl', 13)]): p.append("identifier-consonant-cluster inventory")
 if any("identifier-consonant-cluster" in t for t in md_texts): p.append("md identifier-consonant-cluster anchor divergence")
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
  self.assertTrue(problems(src+"\nbcdf=1\n",[]))
  self.assertTrue(problems(src,["identifier-consonant-cluster"]))
if __name__=="__main__": unittest.main()
