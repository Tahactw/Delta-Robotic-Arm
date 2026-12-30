import ast,collections,math,os,unittest
# Distinct case-sensitively; modal/antimodal frequency values.
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/pid_compare.py")
def med7(xs):
 n=len(xs); h=(n-1)*0.5; lo=math.floor(h); hi=math.ceil(h); return xs[lo]+(h-lo)*(xs[hi]-xs[lo])
def inventory(src_text):
 ids=[]
 for node in ast.walk(ast.parse(src_text)):
  if isinstance(node,ast.Name): ids.append(node.id)
  elif isinstance(node,ast.arg): ids.append(node.arg)
  elif isinstance(node,(ast.FunctionDef,ast.AsyncFunctionDef,ast.ClassDef)): ids.append(node.name)
  elif isinstance(node,ast.Attribute): ids.append(node.attr)
  elif isinstance(node,ast.keyword) and node.arg: ids.append(node.arg)
 freq=collections.Counter(ids); n=len(freq); N=len(ids); xs=sorted(freq.values()); r12=lambda x: round(x,12)
 mu=N/n if n else 0.0; med=med7(xs) if n else 0.0
 s=math.sqrt(sum((f-mu)**2 for f in freq.values())/n) if n else 0.0
 c=collections.Counter(freq.values())
 if n:
  cmax=max(c.values()); cmin=min(c.values())
  modal=sorted(v for v,k in c.items() if k==cmax); anti=sorted(v for v,k in c.items() if k==cmin)
  m=modal[0]; a=anti[0]; cm=c[m]; ca=c[a]
 else:
  modal=[]; anti=[]; m=0; a=0; cm=0; ca=0
 ratio=lambda x,d: r12(x/d) if d else 0.0
 bands=[sorted(i for i,k in freq.items() if k<m),
  sorted(i for i,k in freq.items() if k==m),
  sorted(i for i,k in freq.items() if k>m),
  sorted(i for i,k in freq.items() if k==a)] if n else [[],[],[],[]]
 ranked=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0])); bottom=sorted(freq.items(),key=lambda kv:(kv[1],kv[0]))
 shares=tuple(round(sum(k for _,k in ranked[:j])/N,12) if N else 0.0 for j in (1,5,10))
 fmax=max(freq.values()); fmin=min(freq.values())
 return (N,n,fmax,sorted(i for i,k in freq.items() if k==fmax),fmin,sorted(i for i,k in freq.items() if k==fmin),
  r12(mu),r12(med),r12(s),modal,anti,m,a,cm,ca,len(modal),len(anti),
  ratio(cm,n),ratio(ca,n),r12(m-mu),r12(m-med),r12(a-mu),
  ratio(m,a),ratio(m,mu),ratio(a,mu),ratio(cm,ca),ratio(m-a,mu),ratio(m,mu+med),
  tuple(len(x) for x in bands),tuple(bands),shares,ranked[:10],bottom[:10],
  sorted(c.items()))
def problems(src_text,md_texts):
 p=[]
 if inventory(src_text)!=(471, 147, 18, ['r', 'rows', 'x'], 1, ['ArgumentParser', 'DictReader', 'FeedforwardParams', 'TorqueController', '__file__', '__name__', 'action', 'alpha', 'append', 'argparse', 'axhline', 'cap', 'dirname', 'dpi', 'dump', 'dumps', 'effector_mass', 'enumerate', 'exist_ok', 'figsize', 'gravity', 'grid', 'help', 'insert', 'items', 'legend', 'list', 'log', 'ls', 'lw', 'makedirs', 'matplotlib', 'min', 'newline', 'parse_args', 'plt', 'print', 'rod_mass', 'saturation_fraction', 'savefig', 'set_xlabel', 'sharex', 'split', 'step', 'subplots', 'suptitle', 'sys', 'tanh', 'tight_layout', 'upper_arm_inertia', 'use', 'writer'], 3.204081632653, 2.0, 3.221819267851, [1], [12, 15], 1, 12, 52, 1, 1, 2, 0.353741496599, 0.006802721088, -2.204081632653, -1.0, 8.795918367347, 0.083333333333, 0.312101910828, 3.745222929936, 52.0, -3.433121019108, 0.192156862745, (0, 52, 95, 1), ([], ['ArgumentParser', 'DictReader', 'FeedforwardParams', 'TorqueController', '__file__', '__name__', 'action', 'alpha', 'append', 'argparse', 'axhline', 'cap', 'dirname', 'dpi', 'dump', 'dumps', 'effector_mass', 'enumerate', 'exist_ok', 'figsize', 'gravity', 'grid', 'help', 'insert', 'items', 'legend', 'list', 'log', 'ls', 'lw', 'makedirs', 'matplotlib', 'min', 'newline', 'parse_args', 'plt', 'print', 'rod_mass', 'saturation_fraction', 'savefig', 'set_xlabel', 'sharex', 'split', 'step', 'subplots', 'suptitle', 'sys', 'tanh', 'tight_layout', 'upper_arm_inertia', 'use', 'writer'], ['DAMPING', 'DT', 'FRICTION', 'INTEGRAL_CLAMP', 'KD', 'KI_PID', 'KP', 'Q_START', 'Q_STEP', 'TORQUE_CAP_NM', 'T_END', '_', 'abs', 'add_argument', 'ap', 'args', 'ax', 'axes', 'band', 'bench', 'c', 'col', 'cos', 'csv', 'ctl', 'default', 'e', 'err', 'f', 'ff', 'fig', 'float', 'gazebo', 'grav', 'grav_actual', 'grav_ff', 'i', 'indent', 'inertia', 'int', 'integral', 'item', 'join', 'json', 'k', 'key', 'ki', 'l_upper', 'label', 'len', 'm', 'main', 'math', 'max', 'name', 'open', 'os', 'out', 'out_dir', 'p', 'parse_gazebo_log', 'path', 'payload', 'payload_kg', 'payload_mass', 'plant_coeffs', 'plot', 'q', 'qd', 'qdd', 'qdes', 'qq', 'r', 'range', 'rows', 'run_step', 'sel', 'series', 'set_title', 'settling', 'sqrt', 'ss', 'stats', 'sum', 'sweep', 't', 'tau', 'taus', 'tip', 'track', 'upper_arm_com', 'upper_arm_mass', 'w', 'writerow', 'x'], ['p']), (0.03821656051, 0.171974522293, 0.265392781316), [('r', 18), ('rows', 18), ('x', 18), ('_', 15), ('p', 12), ('axes', 9), ('col', 9), ('path', 9), ('t', 9), ('ki', 8)], [('ArgumentParser', 1), ('DictReader', 1), ('FeedforwardParams', 1), ('TorqueController', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('alpha', 1), ('append', 1), ('argparse', 1)], [(1, 52), (2, 32), (3, 23), (4, 12), (5, 4), (6, 8), (7, 3), (8, 4), (9, 4), (12, 1), (15, 1), (18, 3)]): p.append("identifier-mode inventory")
 if any("identifier-mode" in t for t in md_texts): p.append("md identifier-mode anchor divergence")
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
  self.assertTrue(problems(src,["identifier-mode"]))
if __name__=="__main__": unittest.main()
