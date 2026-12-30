import ast,collections,math,os,unittest
# Distinct case-sensitively; power (generalized) means M(p).
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/pid_compare.py")
PS=(-3,-2,-1,-0.5,0,0.5,1,2,3)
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
 def M(p):
  if n==0: return 0.0
  if p==0: return math.exp(sum(math.log(f) for f in freq.values())/n)
  return (sum(f**p for f in freq.values())/n)**(1/p)
 ms=[M(p) for p in PS]
 bands=[sorted(i for i,c in freq.items() if c<ms[2]),
  sorted(i for i,c in freq.items() if ms[2]<=c<ms[4]),
  sorted(i for i,c in freq.items() if ms[4]<=c<mu),
  sorted(i for i,c in freq.items() if mu<=c<ms[7]),
  sorted(i for i,c in freq.items() if c>=ms[7])] if n else [[],[],[],[],[]]
 ranked=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0])); bottom=sorted(freq.items(),key=lambda kv:(kv[1],kv[0]))
 shares=tuple(round(sum(c for _,c in ranked[:k])/N,12) if N else 0.0 for k in (1,5,10))
 mx=max(freq.values()); mn=min(freq.values())
 return (N,n,mx,sorted(i for i,c in freq.items() if c==mx),mn,sorted(i for i,c in freq.items() if c==mn),
  r12(mu),r12(med),r12(s),tuple(r12(m) for m in ms),
  tuple(r12(m/mu) if mu else 0.0 for m in ms),
  tuple(r12(ms[i+1]-ms[i]) for i in range(len(ms)-1)),r12(ms[-1]-ms[0]),
  tuple(len(b) for b in bands),tuple(bands),shares,ranked[:10],bottom[:10],
  sorted(collections.Counter(freq.values()).items()))
def problems(src_text,md_texts):
 p=[]
 if inventory(src_text)!=(471, 147, 18, ['r', 'rows', 'x'], 1, ['ArgumentParser', 'DictReader', 'FeedforwardParams', 'TorqueController', '__file__', '__name__', 'action', 'alpha', 'append', 'argparse', 'axhline', 'cap', 'dirname', 'dpi', 'dump', 'dumps', 'effector_mass', 'enumerate', 'exist_ok', 'figsize', 'gravity', 'grid', 'help', 'insert', 'items', 'legend', 'list', 'log', 'ls', 'lw', 'makedirs', 'matplotlib', 'min', 'newline', 'parse_args', 'plt', 'print', 'rod_mass', 'saturation_fraction', 'savefig', 'set_xlabel', 'sharex', 'split', 'step', 'subplots', 'suptitle', 'sys', 'tanh', 'tight_layout', 'upper_arm_inertia', 'use', 'writer'], 3.204081632653, 2.0, 3.221819267851, (1.370291871141, 1.516949077291, 1.782041044094, 1.994162078132, 2.287936845768, 2.686659110185, 3.204081632653, 4.543815412558, 6.047804058202), (0.427670711375, 0.473442705651, 0.556178415036, 0.622381795086, 0.714069461418, 0.838511442032, 1.0, 1.418133472709, 1.887531202878), (0.14665720615, 0.265091966803, 0.212121034038, 0.293774767636, 0.398722264417, 0.517422522468, 1.339733779905, 1.503988645644), 4.677512187061, (52, 32, 23, 12, 28), (['ArgumentParser', 'DictReader', 'FeedforwardParams', 'TorqueController', '__file__', '__name__', 'action', 'alpha', 'append', 'argparse', 'axhline', 'cap', 'dirname', 'dpi', 'dump', 'dumps', 'effector_mass', 'enumerate', 'exist_ok', 'figsize', 'gravity', 'grid', 'help', 'insert', 'items', 'legend', 'list', 'log', 'ls', 'lw', 'makedirs', 'matplotlib', 'min', 'newline', 'parse_args', 'plt', 'print', 'rod_mass', 'saturation_fraction', 'savefig', 'set_xlabel', 'sharex', 'split', 'step', 'subplots', 'suptitle', 'sys', 'tanh', 'tight_layout', 'upper_arm_inertia', 'use', 'writer'], ['DAMPING', 'FRICTION', 'TORQUE_CAP_NM', 'add_argument', 'band', 'cos', 'csv', 'ff', 'grav', 'grav_actual', 'grav_ff', 'i', 'indent', 'int', 'integral', 'item', 'json', 'l_upper', 'm', 'main', 'parse_gazebo_log', 'payload_mass', 'plot', 'qdd', 'range', 'sel', 'set_title', 'settling', 'sweep', 'upper_arm_com', 'upper_arm_mass', 'writerow'], ['INTEGRAL_CLAMP', 'KD', 'KI_PID', 'KP', 'T_END', 'abs', 'ax', 'c', 'default', 'err', 'gazebo', 'join', 'key', 'open', 'out', 'plant_coeffs', 'qdes', 'run_step', 'series', 'sqrt', 'ss', 'tip', 'w'], ['Q_START', 'ap', 'bench', 'fig', 'inertia', 'k', 'label', 'out_dir', 'qq', 'stats', 'taus', 'track'], ['DT', 'Q_STEP', '_', 'args', 'axes', 'col', 'ctl', 'e', 'f', 'float', 'ki', 'len', 'math', 'max', 'name', 'os', 'p', 'path', 'payload', 'payload_kg', 'q', 'qd', 'r', 'rows', 'sum', 't', 'tau', 'x']), (0.03821656051, 0.171974522293, 0.265392781316), [('r', 18), ('rows', 18), ('x', 18), ('_', 15), ('p', 12), ('axes', 9), ('col', 9), ('path', 9), ('t', 9), ('ki', 8)], [('ArgumentParser', 1), ('DictReader', 1), ('FeedforwardParams', 1), ('TorqueController', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('alpha', 1), ('append', 1), ('argparse', 1)], [(1, 52), (2, 32), (3, 23), (4, 12), (5, 4), (6, 8), (7, 3), (8, 4), (9, 4), (12, 1), (15, 1), (18, 3)]): p.append("identifier-power-mean inventory")
 if any("identifier-power-mean" in t for t in md_texts): p.append("md identifier-power-mean anchor divergence")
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
  self.assertTrue(problems(src,["identifier-power-mean"]))
if __name__=="__main__": unittest.main()
