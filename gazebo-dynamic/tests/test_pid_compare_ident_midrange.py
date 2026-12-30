import ast,collections,math,os,unittest
# Distinct case-sensitively; midrange/range/half-range.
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
 fmin=min(freq.values()) if n else 0; fmax=max(freq.values()) if n else 0
 M=(fmin+fmax)/2; R=fmax-fmin; H=R/2
 ratio=lambda a,d: r12(a/d) if d else 0.0
 bands=[sorted(i for i,c in freq.items() if c<M),
  sorted(i for i,c in freq.items() if c==M),
  sorted(i for i,c in freq.items() if c>M),
  sorted(i for i,c in freq.items() if abs(c-M)<=H/2),
  sorted(i for i,c in freq.items() if abs(c-M)>H/2)] if n else [[],[],[],[],[]]
 ranked=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0])); bottom=sorted(freq.items(),key=lambda kv:(kv[1],kv[0]))
 shares=tuple(round(sum(c for _,c in ranked[:k])/N,12) if N else 0.0 for k in (1,5,10))
 return (N,n,fmax,sorted(i for i,c in freq.items() if c==fmax),fmin,sorted(i for i,c in freq.items() if c==fmin),
  r12(mu),r12(med),r12(s),fmin,fmax,r12(M),r12(R),r12(H),r12(M-mu),r12(M-med),
  ratio(R,mu),ratio(M,mu),ratio(H,mu),ratio(R,fmax+fmin),ratio(M,mu+med),
  r12(mu-H),r12(mu+H),r12(M-H),r12(M+H),
  tuple(len(x) for x in bands),tuple(bands),shares,ranked[:10],bottom[:10],
  sorted(collections.Counter(freq.values()).items()))
def problems(src_text,md_texts):
 p=[]
 if inventory(src_text)!=(471, 147, 18, ['r', 'rows', 'x'], 1, ['ArgumentParser', 'DictReader', 'FeedforwardParams', 'TorqueController', '__file__', '__name__', 'action', 'alpha', 'append', 'argparse', 'axhline', 'cap', 'dirname', 'dpi', 'dump', 'dumps', 'effector_mass', 'enumerate', 'exist_ok', 'figsize', 'gravity', 'grid', 'help', 'insert', 'items', 'legend', 'list', 'log', 'ls', 'lw', 'makedirs', 'matplotlib', 'min', 'newline', 'parse_args', 'plt', 'print', 'rod_mass', 'saturation_fraction', 'savefig', 'set_xlabel', 'sharex', 'split', 'step', 'subplots', 'suptitle', 'sys', 'tanh', 'tight_layout', 'upper_arm_inertia', 'use', 'writer'], 3.204081632653, 2.0, 3.221819267851, 1, 18, 9.5, 17, 8.5, 6.295918367347, 7.5, 5.305732484076, 2.964968152866, 2.652866242038, 0.894736842105, 1.825490196078, -5.295918367347, 11.704081632653, 1.0, 18.0, (142, 0, 5, 20, 127), (['ArgumentParser', 'DAMPING', 'DT', 'DictReader', 'FRICTION', 'FeedforwardParams', 'INTEGRAL_CLAMP', 'KD', 'KI_PID', 'KP', 'Q_START', 'Q_STEP', 'TORQUE_CAP_NM', 'T_END', 'TorqueController', '__file__', '__name__', 'abs', 'action', 'add_argument', 'alpha', 'ap', 'append', 'argparse', 'args', 'ax', 'axes', 'axhline', 'band', 'bench', 'c', 'cap', 'col', 'cos', 'csv', 'ctl', 'default', 'dirname', 'dpi', 'dump', 'dumps', 'e', 'effector_mass', 'enumerate', 'err', 'exist_ok', 'f', 'ff', 'fig', 'figsize', 'float', 'gazebo', 'grav', 'grav_actual', 'grav_ff', 'gravity', 'grid', 'help', 'i', 'indent', 'inertia', 'insert', 'int', 'integral', 'item', 'items', 'join', 'json', 'k', 'key', 'ki', 'l_upper', 'label', 'legend', 'len', 'list', 'log', 'ls', 'lw', 'm', 'main', 'makedirs', 'math', 'matplotlib', 'max', 'min', 'name', 'newline', 'open', 'os', 'out', 'out_dir', 'parse_args', 'parse_gazebo_log', 'path', 'payload', 'payload_kg', 'payload_mass', 'plant_coeffs', 'plot', 'plt', 'print', 'q', 'qd', 'qdd', 'qdes', 'qq', 'range', 'rod_mass', 'run_step', 'saturation_fraction', 'savefig', 'sel', 'series', 'set_title', 'set_xlabel', 'settling', 'sharex', 'split', 'sqrt', 'ss', 'stats', 'step', 'subplots', 'sum', 'suptitle', 'sweep', 'sys', 't', 'tanh', 'tau', 'taus', 'tight_layout', 'tip', 'track', 'upper_arm_com', 'upper_arm_inertia', 'upper_arm_mass', 'use', 'w', 'writer', 'writerow'], [], ['_', 'p', 'r', 'rows', 'x'], ['DT', 'args', 'axes', 'col', 'e', 'f', 'float', 'ki', 'len', 'math', 'max', 'name', 'p', 'path', 'payload', 'q', 'qd', 'sum', 't', 'tau'], ['ArgumentParser', 'DAMPING', 'DictReader', 'FRICTION', 'FeedforwardParams', 'INTEGRAL_CLAMP', 'KD', 'KI_PID', 'KP', 'Q_START', 'Q_STEP', 'TORQUE_CAP_NM', 'T_END', 'TorqueController', '_', '__file__', '__name__', 'abs', 'action', 'add_argument', 'alpha', 'ap', 'append', 'argparse', 'ax', 'axhline', 'band', 'bench', 'c', 'cap', 'cos', 'csv', 'ctl', 'default', 'dirname', 'dpi', 'dump', 'dumps', 'effector_mass', 'enumerate', 'err', 'exist_ok', 'ff', 'fig', 'figsize', 'gazebo', 'grav', 'grav_actual', 'grav_ff', 'gravity', 'grid', 'help', 'i', 'indent', 'inertia', 'insert', 'int', 'integral', 'item', 'items', 'join', 'json', 'k', 'key', 'l_upper', 'label', 'legend', 'list', 'log', 'ls', 'lw', 'm', 'main', 'makedirs', 'matplotlib', 'min', 'newline', 'open', 'os', 'out', 'out_dir', 'parse_args', 'parse_gazebo_log', 'payload_kg', 'payload_mass', 'plant_coeffs', 'plot', 'plt', 'print', 'qdd', 'qdes', 'qq', 'r', 'range', 'rod_mass', 'rows', 'run_step', 'saturation_fraction', 'savefig', 'sel', 'series', 'set_title', 'set_xlabel', 'settling', 'sharex', 'split', 'sqrt', 'ss', 'stats', 'step', 'subplots', 'suptitle', 'sweep', 'sys', 'tanh', 'taus', 'tight_layout', 'tip', 'track', 'upper_arm_com', 'upper_arm_inertia', 'upper_arm_mass', 'use', 'w', 'writer', 'writerow', 'x']), (0.03821656051, 0.171974522293, 0.265392781316), [('r', 18), ('rows', 18), ('x', 18), ('_', 15), ('p', 12), ('axes', 9), ('col', 9), ('path', 9), ('t', 9), ('ki', 8)], [('ArgumentParser', 1), ('DictReader', 1), ('FeedforwardParams', 1), ('TorqueController', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('alpha', 1), ('append', 1), ('argparse', 1)], [(1, 52), (2, 32), (3, 23), (4, 12), (5, 4), (6, 8), (7, 3), (8, 4), (9, 4), (12, 1), (15, 1), (18, 3)]): p.append("identifier-midrange inventory")
 if any("identifier-midrange" in t for t in md_texts): p.append("md identifier-midrange anchor divergence")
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
  self.assertTrue(problems(src,["identifier-midrange"]))
if __name__=="__main__": unittest.main()
