import ast,collections,math,os,unittest
# Distinct case-sensitively; harmonic/geometric/quadratic/contraharmonic means.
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
 mu=N/n if n else 0.0
 H=n/sum(1/f for f in freq.values()) if n else 0.0
 G=math.exp(sum(math.log(f) for f in freq.values())/n) if n else 0.0
 Q=math.sqrt(sum(f*f for f in freq.values())/n) if n else 0.0
 C=sum(f*f for f in freq.values())/N if N else 0.0
 med=med7(xs) if n else 0.0
 s=math.sqrt(sum((f-mu)**2 for f in freq.values())/n) if n else 0.0
 ratio=lambda a,b: r12(a/b) if b else 0.0
 bands=[sorted(i for i,c in freq.items() if c<H),
  sorted(i for i,c in freq.items() if H<=c<G),
  sorted(i for i,c in freq.items() if G<=c<mu),
  sorted(i for i,c in freq.items() if mu<=c<Q),
  sorted(i for i,c in freq.items() if c>=Q)] if n else [[],[],[],[],[]]
 ranked=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0])); bottom=sorted(freq.items(),key=lambda kv:(kv[1],kv[0]))
 shares=tuple(round(sum(c for _,c in ranked[:k])/N,12) if N else 0.0 for k in (1,5,10))
 mx=max(freq.values()); mn=min(freq.values())
 return (N,n,mx,sorted(i for i,c in freq.items() if c==mx),mn,sorted(i for i,c in freq.items() if c==mn),
  r12(H),r12(G),r12(mu),r12(med),r12(Q),r12(C),r12(s),
  (ratio(H,mu),ratio(G,mu),ratio(med,mu),ratio(Q,mu),ratio(C,mu),ratio(H,G),ratio(G,med)),
  tuple(len(b) for b in bands),tuple(bands),shares,ranked[:10],bottom[:10],
  sorted(collections.Counter(freq.values()).items()))
def problems(src_text,md_texts):
 p=[]
 if inventory(src_text)!=(471, 147, 18, ['r', 'rows', 'x'], 1, ['ArgumentParser', 'DictReader', 'FeedforwardParams', 'TorqueController', '__file__', '__name__', 'action', 'alpha', 'append', 'argparse', 'axhline', 'cap', 'dirname', 'dpi', 'dump', 'dumps', 'effector_mass', 'enumerate', 'exist_ok', 'figsize', 'gravity', 'grid', 'help', 'insert', 'items', 'legend', 'list', 'log', 'ls', 'lw', 'makedirs', 'matplotlib', 'min', 'newline', 'parse_args', 'plt', 'print', 'rod_mass', 'saturation_fraction', 'savefig', 'set_xlabel', 'sharex', 'split', 'step', 'subplots', 'suptitle', 'sys', 'tanh', 'tight_layout', 'upper_arm_inertia', 'use', 'writer'], 1.782041044094, 2.287936845768, 3.204081632653, 2.0, 4.543815412558, 6.443736730361, 3.221819267851, (0.556178415036, 0.714069461418, 0.624203821656, 1.418133472709, 2.011102546418, 0.77888559179, 1.143968422884), (52, 32, 23, 12, 28), (['ArgumentParser', 'DictReader', 'FeedforwardParams', 'TorqueController', '__file__', '__name__', 'action', 'alpha', 'append', 'argparse', 'axhline', 'cap', 'dirname', 'dpi', 'dump', 'dumps', 'effector_mass', 'enumerate', 'exist_ok', 'figsize', 'gravity', 'grid', 'help', 'insert', 'items', 'legend', 'list', 'log', 'ls', 'lw', 'makedirs', 'matplotlib', 'min', 'newline', 'parse_args', 'plt', 'print', 'rod_mass', 'saturation_fraction', 'savefig', 'set_xlabel', 'sharex', 'split', 'step', 'subplots', 'suptitle', 'sys', 'tanh', 'tight_layout', 'upper_arm_inertia', 'use', 'writer'], ['DAMPING', 'FRICTION', 'TORQUE_CAP_NM', 'add_argument', 'band', 'cos', 'csv', 'ff', 'grav', 'grav_actual', 'grav_ff', 'i', 'indent', 'int', 'integral', 'item', 'json', 'l_upper', 'm', 'main', 'parse_gazebo_log', 'payload_mass', 'plot', 'qdd', 'range', 'sel', 'set_title', 'settling', 'sweep', 'upper_arm_com', 'upper_arm_mass', 'writerow'], ['INTEGRAL_CLAMP', 'KD', 'KI_PID', 'KP', 'T_END', 'abs', 'ax', 'c', 'default', 'err', 'gazebo', 'join', 'key', 'open', 'out', 'plant_coeffs', 'qdes', 'run_step', 'series', 'sqrt', 'ss', 'tip', 'w'], ['Q_START', 'ap', 'bench', 'fig', 'inertia', 'k', 'label', 'out_dir', 'qq', 'stats', 'taus', 'track'], ['DT', 'Q_STEP', '_', 'args', 'axes', 'col', 'ctl', 'e', 'f', 'float', 'ki', 'len', 'math', 'max', 'name', 'os', 'p', 'path', 'payload', 'payload_kg', 'q', 'qd', 'r', 'rows', 'sum', 't', 'tau', 'x']), (0.03821656051, 0.171974522293, 0.265392781316), [('r', 18), ('rows', 18), ('x', 18), ('_', 15), ('p', 12), ('axes', 9), ('col', 9), ('path', 9), ('t', 9), ('ki', 8)], [('ArgumentParser', 1), ('DictReader', 1), ('FeedforwardParams', 1), ('TorqueController', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('alpha', 1), ('append', 1), ('argparse', 1)], [(1, 52), (2, 32), (3, 23), (4, 12), (5, 4), (6, 8), (7, 3), (8, 4), (9, 4), (12, 1), (15, 1), (18, 3)]): p.append("identifier-harmonic inventory")
 if any("identifier-harmonic" in t for t in md_texts): p.append("md identifier-harmonic anchor divergence")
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
  self.assertTrue(problems(src,["identifier-harmonic"]))
if __name__=="__main__": unittest.main()
